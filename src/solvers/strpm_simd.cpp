/*
 * Copyright 2017-2018 Tom van Dijk, Johannes Kepler University Linz
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include <bitset>
#include "oink/intrinsics.hpp"
#include "strpm_simd.hpp"
#include "tl.hpp"

namespace pg {

STRPM_SIMDSolver::STRPM_SIMDSolver(Oink& oink, Game& game) : STRPMBase(oink, game)
{
}

STRPM_SIMDSolver::~STRPM_SIMDSolver()
{
}

/**
 * Set tmp := min { m | m >_p tmp }
 */
void
STRPM_SIMDSolver::prog_tmp(int pindex, int h)
{
    if (k == 1 and tmp_nlanes == 0)
    {
        // We can immediately handle k = 1, it's just one branch and top
        tmp_levels[0] = TOP_SENTINEL;
        tmp_nlanes = 1;
        tmp_bits = 0;
        tmp_masks = 0;
        fill_inactive_tmp();
        return;
    }

    // Simple case 1: Top >_p Top
    if (tmp_levels[0] == TOP_SENTINEL) return; // already Top

    // NOTE: k=2,t=1 specialization was removed because the assumption that
    // Case A always does a full reset is incorrect: for bit patterns "00" and
    // "01" (bits=0x00/0x01, mask=0x03), countl_one yields 6, giving
    // reset_bits=7 < 8, which triggers a partial reset.

    // --- NLB (Non-Leading-Bit) counting across all 8 bitstring lanes ---
    // Each bitstring is stored as bits/mask pair. The mask has a 1 for each
    // position in the string, and bits holds the actual bit values.
    // NLB count for a single string = popcount(mask) - 1 (subtract the leading bit).
    // For empty strings (mask==0), NLB contribution is 0.
    simd_u16x8_mask has_bits = (tmp_masks > 0);
    simd_u16x8 per_elem = simd_popcount_u16x8(tmp_masks);
    stdx::where(has_bits, per_elem) = per_elem - simd_u16x8(1);
    // Build inclusive prefix sum: nlb_counts[i] = total NLB in lanes 0..i
    // Uses parallel scan (3 dependent steps) on SSE2/NEON, sequential fallback otherwise.
    simd_u16x8 nlb_counts = simd_prefix_sum_inclusive_u16x8(per_elem);
    // nlb_before[i] = total NLB in lanes 0..i-1 (exclusive prefix sum)
    simd_u16x8 nlb_before = nlb_counts - per_elem;

    // --- Per-lane predicates (unified uint16 — no narrowing needed) ---
    // tmp_levels is simd_u16x8, so predicates use it directly — no reload needed.
    // smaller_than_p: lane i's level is at or before the priority index pindex.
    // all_filled_after: from lane i onward, every remaining level slot is occupied.

    // smaller_than_p[i]: tmp_levels[i] <= pindex
    simd_u16x8_mask stp_mask = (tmp_levels <= simd_u16x8(static_cast<uint16_t>(pindex)));

    // all_filled_after[i]: tmp_levels[i] == (h-1-tmp_nlanes) + i
    //   levels are non-decreasing and cover [levels[0], h-2] with no gaps iff this holds.
    simd_u16x8 expected_afa =
        simd_u16x8(static_cast<uint16_t>(h - 1 - static_cast<int>(tmp_nlanes))) + LANE_INDICES;
    simd_u16x8_mask afa_mask = (tmp_levels == expected_afa);

    // With unified uint16, level predicates are directly usable as masks —
    // no int16→uint8 narrowing conversion needed.
    simd_u16x8_mask smaller_than_p = has_bits and stp_mask;

    // --- Determine which lanes have no valid successor (are "stuck") ---
    // clear_first_bit = 0xFFFE: mask to ignore bit position 0 (the leading bit).
    // pattern_zero_and_ones: what the bits look like if leading bit is 0 and
    //   all NLB positions are 1 (i.e., the string is 01^j).
    simd_u16x8 clear_first_bit(static_cast<uint16_t>(0xFFFE));
    simd_u16x8 pattern_zero_and_ones = tmp_masks & clear_first_bit;

    // A lane has no successor when:
    //   1) nlb_before == t: all t NLB slots are already used in earlier lanes, OR
    //   2) nlb_counts == t (all t NLB used up to and including this lane) AND either:
    //      a) bits == 01^j pattern AND all levels after this are filled (can't reset
    //         downward because there's nowhere to put new strings), OR
    //      b) bits == mask, i.e. all positions are 1 (string is 1^j, maximum value)
    simd_u16x8 t16(static_cast<uint16_t>(t));
    simd_u16x8_mask no_successor = has_bits and ((nlb_before == t16) or ((nlb_counts == t16) and (
             ((tmp_bits == pattern_zero_and_ones) and afa_mask)
          or (tmp_bits == tmp_masks)))
    );

    // A lane has a successor if it's before pindex, non-empty, and not stuck.
    simd_u16x8_mask has_successor = smaller_than_p and has_bits and !no_successor;

    // --- Find the rightmost (highest-index) lane that can be incremented ---
    // We search from the right so that the resulting measure is the smallest
    // value strictly greater than the current one (lexicographic successor).
    int match = stdx::none_of(has_successor) ? -1 : stdx::find_last_set(has_successor);
    if (match == -1)
    {
        // No lane can be incremented. Two sub-cases:
        if (tmp_levels[0] == 0)
        {
            // Already at the maximum for this level structure => overflow to Top
            tmp_nlanes = 1;
            tmp_levels[0] = TOP_SENTINEL;
            fill_inactive_tmp();
            return;
        }
        else
        {
            // Shift the first string to an earlier level and reset its bits to "1"
            // (the smallest non-empty bitstring with leading bit 1).
            tmp_bits[0] = 1;
            match = 0;
            tmp_levels[0] = static_cast<uint16_t>(std::min(static_cast<int>(tmp_levels[0]) - 1, pindex)); // min needs int for signedness
        }
    }
    else if (nlb_counts[match] == t)
    {
        // Case A: All t NLB slots are consumed up to this lane.
        // The string ends with a pattern like ...10...01^j (trailing ones after
        // the last zero). We must "carry": erase the trailing 01^j suffix.

        // Count leading ones in the 8-bit encoding and the zero at the carry.
        const uint16_t zeros = tmp_masks[match] & ~tmp_bits[match];
        int reset_bits = intrinsics::countl_zero64(zeros) - (64 - 8) + 1;
        int current_bits = intrinsics::popcount64(static_cast<uint16_t>(tmp_masks[match]));
        // Clear the top reset_bits positions in both bits and mask:
        // (1 << (8 - reset_bits)) - 1 produces a mask keeping only the lower bits.
        tmp_bits[match] &= (1u << (8-reset_bits)) - 1;
        tmp_masks[match] &= (1u << (8-reset_bits)) - 1;
        if (reset_bits < 8)
        {
            // Partial reset: some bits remain in this lane. Update NLB count
            // and move to the next lane for the tail fill.
            nlb_counts[match] -= current_bits - intrinsics::popcount64(static_cast<uint16_t>(tmp_masks[match]));
            match++;
            if (match < k-1)
            {
                tmp_levels[match] = tmp_levels[match-1] + 1;
                tmp_bits[match] = 0;
            }
        }
        else
        {
            // Full reset: entire string in this lane was erased.
            // Keep the lane but move it to the next available level.
            nlb_counts[match] -= (current_bits - 1);
            if ((match + 1 == tmp_nlanes and tmp_levels[match] < h-2) or
                (match + 1 < tmp_nlanes and tmp_levels[match] + 1 < tmp_levels[match + 1]) )
            {
                // There's a gap — place this empty string at the next level.
                tmp_levels[match] = (match + 1 == tmp_nlanes)
                    ? tmp_levels[match] + 1
                    : tmp_levels[match + 1] - 1;
            }
            else tmp_levels[match] = tmp_levels[match] + 1;
        }
    }
    else
    {
        // Case B: There are still unused NLB slots available.
        // We can grow the measure by appending a bit.
        if ((match + 1 < tmp_nlanes and tmp_levels[match] + 1 < tmp_levels[match + 1] and tmp_levels[match] != pindex))
        {
            // There's an empty level between this lane and the next —
            // start a new string there with leading bit 1.
            match++;
            tmp_bits[match] = 1;
            tmp_levels[match] = static_cast<uint16_t>(std::min(pindex, static_cast<int>(tmp_levels[match]) - 1)); // min needs int for signedness
        }
        else
        {
            // Extend the current string by setting the next bit position.
            // first_new = current string length = popcount(mask).
            int first_new = intrinsics::popcount64(static_cast<uint16_t>(tmp_masks[match]));
            tmp_bits[match] |= (1u << first_new);
        }
    }
    if (match < k-1)
    {
        // --- Fill the tail: set all lanes after 'match' to minimum values ---
        // Compute how many NLB are left to distribute, then set this lane's
        // mask to use exactly (t - bits_before + 1) positions (leading bit + NLBs).
        int bits_before = match > 0 ? nlb_counts[match - 1] : 0;
        tmp_masks[match] = (1u << (t - bits_before + 1)) - 1;

        // Append new single-bit strings at consecutive levels after 'match'.
        // Vectorized via simd<uint16_t, 8>: compute the fill range, blend into tmp_levels.
        const int set_to_level = static_cast<int>(tmp_levels[match]) + 1;
        // max_fill: bounded by remaining lane budget (k-2-match) and height budget (h-2-levels[match]).
        // Derivation: original loop ran while nlanes < k-1 AND level <= h-2.
        const int max_fill = std::max(0, std::min(k - 2 - match,
                                                  h - 2 - static_cast<int>(tmp_levels[match])));
        tmp_nlanes = static_cast<uint8_t>(match + 1 + max_fill);
        if (max_fill > 0) {
            // fill_lev[i] = (set_to_level - (match+1)) + i
            //   => fill_lev[match+1] = set_to_level,  fill_lev[match+2] = set_to_level+1, ...
            // set_to_level >= match+1 because levels are non-decreasing (tmp_levels[match] >= match).
            const simd_u16x8 fill_lev =
                simd_u16x8(static_cast<uint16_t>(set_to_level - (match + 1))) + LANE_INDICES;
            // Blend directly into tmp_levels (simd_u16x8 register — no load/store round-trip).
            const simd_u16x8_mask in_range =
                (LANE_INDICES >= simd_u16x8(static_cast<uint16_t>(match + 1))) and
                (LANE_INDICES <  simd_u16x8(static_cast<uint16_t>(match + 1 + max_fill)));
            stdx::where(in_range, tmp_levels) = fill_lev;
        }
        // SIMD bulk-set: for all lanes in (match, tmp_nlanes), set mask=1, bits=0.
        // Lanes beyond tmp_nlanes are zeroed by fill_inactive_tmp below.
        simd_u16x8_mask after_match_mask   = LANE_INDICES > simd_u16x8(static_cast<uint16_t>(match));
        simd_u16x8_mask before_levels_mask = LANE_INDICES < simd_u16x8(tmp_nlanes);
        stdx::where(before_levels_mask and after_match_mask, tmp_masks) = simd_u16x8(1);
        stdx::where(after_match_mask, tmp_bits) = simd_u16x8(0);

        fill_inactive_tmp();
    }
}

/**
 * Write pm to ostream.
 */
void
STRPM_SIMDSolver::stream_pm(std::ostream &out, int idx)
{
    uint8_t nlanes = pm[idx].nlanes;
    if (nlanes > 0 and pm[idx].levels[0] == TOP_SENTINEL) {
        out << " \033[1;33mTop\033[m";
    } else {
        out << " { ";
        int output_level = 0;
        for (int i = 0; i < nlanes; i++) {
            if (i>0) out << ", ";
            while (pm[idx].levels[i] > output_level)
            {
                out << "ε, ";
                output_level++;
            }
            out << std::bitset<8>(pm[idx].bits[i]) << "/" << std::bitset<8>(pm[idx].masks[i]);
        }
        while (output_level < h-2)
        {
            out << ", ε";
            output_level++;
        }
        out << " }";
    }
}

/**
 * Write SIMD state to ostream.
 */
void
STRPM_SIMDSolver::stream_simd(std::ostream &out, simd_u16x8& bits, simd_u16x8& masks, simd_u16x8& levels, uint8_t nlanes)
{
    if (nlanes > 0 and levels[0] == TOP_SENTINEL) {
        out << " \033[1;33mTop\033[m";
    } else {
        out << " { ";
        int output_level = 0;
        for (int i = 0; i < nlanes; i++) {
            if (i>0) out << ", ";
            while (levels[i] > output_level)
            {
                out << "ε, ";
                output_level++;
            }
            out << std::bitset<8>(static_cast<uint8_t>(bits[i])) << "/" << std::bitset<8>(static_cast<uint8_t>(masks[i]));
        }
        while (output_level < h-2)
        {
            out << ", ε";
            output_level++;
        }
        out << " }";
    }
}

/**
 * Compare tmp and best
 * res := -1 :: tmp < best
 * res := 0  :: tmp = best
 * res := 1  :: tmp > best
 */
int
STRPM_SIMDSolver::compare(int pindex)
{
    if (k == 1)
    {
        // It is either empty or Top, so comparing sizes is enough
        if (tmp_nlanes == best_nlanes) return 0;
        else if (tmp_nlanes > 0) return 1;
        else if (best_nlanes > 0) return -1;

    }

    // cases involving Top
    if (tmp_levels[0] == TOP_SENTINEL and best_levels[0] == TOP_SENTINEL) return 0;
    if (tmp_levels[0] == TOP_SENTINEL) return 1;
    if (best_levels[0] == TOP_SENTINEL) return -1;

    // --- k=2 specialization: at most 1 active lane, skip SIMD precompute ---
    if (k == 2)
    {
        // Unequal nlanes: one has a string, the other doesn't
        if (tmp_nlanes == 0 and best_nlanes == 0) return 0;
        if (tmp_nlanes > best_nlanes) return (tmp_bits[0] & 1) == 0 ? -1 : 1;
        if (best_nlanes > tmp_nlanes) return (best_bits[0] & 1) == 0 ? 1 : -1;

        // Both have exactly 1 lane. Compare levels then bitstrings.
        int tl = tmp_levels[0], bl = best_levels[0];
        if (tl > pindex and bl > pindex) return 0;
        if ((tl <= pindex and bl > pindex) or (tl < bl))
            return (tmp_bits[0] & 1) == 0 ? -1 : 1;
        if ((tl > pindex and bl <= pindex) or (tl > bl))
            return (best_bits[0] & 1) == 0 ? 1 : -1;

        // Same level: inline scalar bitstring comparison for lane 0.
        uint16_t tm = tmp_masks[0], bm = best_masks[0];
        uint16_t tb = tmp_bits[0],  bb = best_bits[0];
        if (tm == bm and tb == bb) return 0;

        uint16_t shorter = tm & bm;
        uint16_t d = tm ^ bm;
        uint16_t fld = d & ~(d << 1);
        uint16_t bxor = tb ^ bb;
        uint16_t comb = shorter + fld;
        uint16_t rxor = bxor & comb;

        // Length-based comparison
        bool al = (tm < bm and rxor == fld) or (tm > bm and rxor == 0);
        bool bl2 = (bm < tm and rxor == fld) or (bm > tm and rxor == 0);
        // Bit-based comparison within shared prefix
        uint16_t dbits = shorter & bxor;
        uint16_t fbd = dbits & (uint16_t(0) - dbits);
        bool ag = (dbits > 0) and ((tb & fbd) > 0);
        bool bg = (dbits > 0) and ((bb & fbd) > 0);

        if (ag or (!al and bl2)) return 1;
        if (bg or (al and !bl2)) return -1;
        return 0;
    }

    // --- SIMD precomputation: compare all 8 bitstrings in parallel ---
    // Each bitstring is encoded as (bits, mask) where mask indicates which
    // positions exist. A longer string (more mask bits) is compared by first
    // checking the shared prefix, then the extra bit decides ordering.
    //
    // shorter_string: intersection of masks = positions present in both strings.
    // diff: positions that exist in one string but not the other.
    // first_length_difference: isolate the lowest such position (where lengths diverge).
    //   diff & ~(diff << 1) clears all but the least-significant 1 in each
    //   contiguous run of 1s in diff, giving us the first position where one
    //   string is longer than the other.
    simd_u16x8 shorter_string = tmp_masks & best_masks;
    simd_u16x8 diff = tmp_masks ^ best_masks;
    simd_u16x8 first_length_difference = diff & ~(diff << 1);
    simd_u16x8 bit_xor = tmp_bits ^ best_bits;
    // combined = shared positions + the first extra position.
    // relevant_xor = bit differences within this relevant region.
    simd_u16x8 combined     = shorter_string + first_length_difference;
    simd_u16x8 relevant_xor = bit_xor & combined;
    // a_less: tmp's string is shorter (fewer mask bits) and the extra bit in
    //   best is different from tmp (relevant_xor matches the length diff), OR
    //   tmp is longer but all shared bits are identical (the extra 0-extension wins).
    simd_u16x8_mask a_less = ((tmp_masks < best_masks) and (relevant_xor == first_length_difference)) or
                             ((tmp_masks > best_masks) and (relevant_xor == simd_u16x8(0)));
    simd_u16x8_mask b_less = ((best_masks < tmp_masks) and (relevant_xor == first_length_difference)) or
                             ((best_masks > tmp_masks) and (relevant_xor == simd_u16x8(0)));

    // For strings of equal length (or within the shared prefix), find the
    // first bit position where they differ and check who has the 1.
    // different_bits: positions in the shared region where bits disagree.
    // Isolate the lowest such bit with x & (-x) (two's complement trick).
    simd_u16x8 different_bits = (shorter_string & bit_xor);
    simd_u16x8 first_bit_difference = different_bits & (simd_u16x8(0) - different_bits);
    simd_u16x8_mask a_greater = (different_bits > simd_u16x8(0)) and ((tmp_bits & first_bit_difference) > simd_u16x8(0));
    simd_u16x8_mask b_greater = (different_bits > simd_u16x8(0)) and ((best_bits & first_bit_difference) > simd_u16x8(0));

    // --- Vectorized level + string comparison ---
    // pindex can be negative (when priority exceeds the tree depth).
    // uint16_t wraps -1 to 0xFFFF which would make all levels appear <= pindex.
    // Clamp to 0 and use a flag to force all both_active lanes into both_past.
    const bool pindex_negative = (pindex < 0);
    simd_u16x8 pi(static_cast<uint16_t>(std::max(pindex, 0)));

    simd_u16x8_mask in_tmp  = LANE_INDICES < simd_u16x8(tmp_nlanes);
    simd_u16x8_mask in_best = LANE_INDICES < simd_u16x8(best_nlanes);
    simd_u16x8_mask both_active = in_tmp and in_best;

    simd_u16x8_mask tmp_extra  = in_tmp  and !in_best;
    simd_u16x8_mask best_extra = in_best and !in_tmp;

    // When pindex < 0, every level is "past" the index, so all both_active
    // lanes become both_past and none become tl_earlier/bl_earlier.
    simd_u16x8_mask tl_earlier = pindex_negative
        ? simd_u16x8_mask(false)
        : (both_active and
           (((tmp_levels <= pi) and (best_levels > pi)) or (tmp_levels < best_levels)));
    simd_u16x8_mask bl_earlier = pindex_negative
        ? simd_u16x8_mask(false)
        : (both_active and
           (((best_levels <= pi) and (tmp_levels > pi)) or (best_levels < tmp_levels)));

    simd_u16x8_mask both_past = pindex_negative
        ? both_active
        : (both_active and (tmp_levels > pi) and (best_levels > pi));
    simd_u16x8_mask levels_eq = both_active and !tl_earlier and !bl_earlier and !both_past;

    simd_u16x8_mask tmp_lead1  = (tmp_bits  & simd_u16x8(1)) > simd_u16x8(0);
    simd_u16x8_mask best_lead1 = (best_bits & simd_u16x8(1)) > simd_u16x8(0);

    simd_u16x8_mask tmp_decides  = tmp_extra  or tl_earlier;
    simd_u16x8_mask best_decides = best_extra or bl_earlier;

    simd_u16x8_mask a_wins = (tmp_decides  and tmp_lead1)
                          or (best_decides and !best_lead1)
                          or (levels_eq and (a_greater or (!a_less and b_less)));

    simd_u16x8_mask b_wins = (tmp_decides  and !tmp_lead1)
                          or (best_decides and best_lead1)
                          or (levels_eq and (b_greater or (a_less and !b_less)));

    int cutoff = stdx::none_of(both_past) ? 8 : stdx::find_first_set(both_past);
    simd_u16x8_mask before_cutoff = (cutoff >= 8)
        ? simd_u16x8_mask(true)
        : LANE_INDICES < simd_u16x8(static_cast<uint16_t>(cutoff));
    simd_u16x8_mask deciding = (a_wins or b_wins) and before_cutoff;
    if (stdx::none_of(deciding)) return 0;
    int first = stdx::find_first_set(deciding);
    return a_wins[first] ? 1 : -1;
}

bool
STRPM_SIMDSolver::lift(int v, int target, int &str, int pl)
{
    // check if already Top
    if (pm[v].nlanes > 0 and pm[v].levels[0] == TOP_SENTINEL) return false; // already Top

    const int pr = priority(v);
    const int pindex = h - 2 - (pl == 0 ? pr / 2 + (pr & 1) : pr / 2);

#ifndef NDEBUG
    if (trace >= 2) {
        logger << "\033[37;1mupdating vertex " << label_vertex(v) << " (" << pr << " => " << pindex << ")" << (owner(v)?" (odd)":" (even)") << "\033[m with current measure";
        stream_pm(logger, v);
        logger << std::endl;
    }
#endif

    // For a maximum, only the changed successor can improve the measure.
    if (owner(v) == pl and target != -1) {
        to_tmp(target);
#ifndef NDEBUG
            if (trace >= 2) {
                logger << "to target " << label_vertex(target) << "(" << target << ")" << ":";
                stream_simd(logger, tmp_bits, tmp_masks, tmp_levels, tmp_nlanes);
                logger << " =>";
            }
#endif
        if (pl == (pr&1)) prog_tmp(pindex, h);
        //else trunc_tmp(pindex);
#ifndef NDEBUG
            if (trace >= 2) {
                stream_simd(logger, tmp_bits, tmp_masks, tmp_levels, tmp_nlanes);
                logger << std::endl;
            }
#endif
        to_best(v);
        if (compare(pindex) > 0) {
            from_tmp(v);
#ifndef NDEBUG
            if (trace >= 1) {
                logger << "\033[32;1mnew measure\033[m of \033[36;1m" << label_vertex(v) << "\033[m:";
                stream_simd(logger, tmp_bits, tmp_masks, tmp_levels, tmp_nlanes);
                logger << " (to " << label_vertex(target) << ")\n";
            }
#endif
            return true;
        } else {
            return false;
        }
    }

    const bool do_prog = (pl == (pr&1));
    const bool want_max = (owner(v) == pl);

    bool first = true;
    for (auto edge = outs(v); *edge != -1; ++edge) {
        const int to = *edge;
        if (disabled[to]) continue;

        to_tmp(to);
#ifndef NDEBUG
        if (trace >= 2) {
            logger << "to successor " << label_vertex(to) << " from";
            stream_simd(logger, tmp_bits, tmp_masks, tmp_levels, tmp_nlanes);
            logger << " =>";
        }
#endif
        if (do_prog) prog_tmp(pindex, h);
#ifndef NDEBUG
        if (trace >= 2) {
            stream_simd(logger, tmp_bits, tmp_masks, tmp_levels, tmp_nlanes);
            logger << std::endl;
        }
#endif
        if (first) {
            tmp_to_best();
            str = to;
            // Early exit: if first successor already at Top and we want max, done
            if (want_max and best_nlanes > 0 and best_levels[0] == TOP_SENTINEL) break;
        } else if (want_max) {
            // Early exit: Top is unsurpassable for max
            if (tmp_nlanes > 0 and tmp_levels[0] == TOP_SENTINEL) {
                tmp_to_best();
                str = to;
                break;
            }
            if (compare(pindex) > 0) {
                tmp_to_best();
                str = to;
            }
        } else {
            // we want the min!
            if (compare(pindex) < 0) {
                tmp_to_best();
                str = to;
            }
        }
        first = false;
    }

    // set best to pm if higher
    to_tmp(v);
    if (compare(pindex) < 0) {
#ifndef NDEBUG
        if (trace >= 1) {
            logger << "\033[1;32mnew measure\033[m of \033[36;1m" << label_vertex(v) << "\033[m:";
            stream_simd(logger, best_bits, best_masks, best_levels, best_nlanes);
            logger << " (to " << label_vertex(str) << ")\n";
        }
#endif
        from_best(v);
        return true;
    } else {
        return false;
    }
}

void
STRPM_SIMDSolver::run(int t_val, int k_val, int depth, int player)
{
    t = t_val;
    h = depth + 1;
    k = k_val;
    lift_count = lift_attempt = 0;

#ifndef NDEBUG
    logger << "Strahler-tree parameters for player " << player << ": k = " << k << ", t = " << t << ", h = " << h << std::endl;
#endif

    // Initialize progress measures using AoS layout.
    // Every node is set to the smallest leaf in the tree.
    const int nc = nodecount();

    // Build the initial NodePM pattern once, then fill the entire vector with it.
    NodePM init{};
    init.nlanes  = static_cast<uint8_t>(k - 1);
    init.masks[0] = static_cast<uint16_t>((1 << (t+1)) - 1);
    // init.levels[0] = 0 already (zero-initialised by NodePM{})
    for (int i = 1; i < k-1; i++)
    {
        init.levels[i] = static_cast<uint16_t>(i);
        init.masks[i]  = 1;
    }
    pm.assign(nc, init);

#ifndef NDEBUG
    if (trace >= 1)
    {
        logger << "Initial PM: " << std::endl;
        stream_pm(logger, 0);
        logger << std::endl;
    }
#endif

    std::vector<int> choice(nodecount(), -1);
    for (int n=nodecount()-1; n>=0; n--) {
        if (disabled[n]) continue;
        lift_attempt++;
        if (lift(n, -1, choice[n], player)) {
            lift_count++;
            // lift_counters[n]++;
            for (auto curedge = ins(n); *curedge != -1; curedge++) {
                int from = *curedge;
                if (disabled[from]) continue;
                lift_attempt++;
                if (lift(from, n, choice[from], player)) {
                    lift_count++;
                    // lift_counters[from]++;
                    todo_push(from);
                }
            }
        }
    }

    while (!Q.empty()) {
        int n = todo_pop();
        for (auto curedge = ins(n); *curedge != -1; curedge++) {
            int from = *curedge;
            if (disabled[from]) continue;
            // A minimum can only rise if its chosen successor changed or is pending.
            if (owner(from) != player && choice[from] != n && !dirty[choice[from]]) continue;
            lift_attempt++;
            if (lift(from, n, choice[from], player)) {
                lift_count++;
                // lift_counters[from]++;
                todo_push(from);
            }
        }
    }

    /**
     * Derive strategies.
     */

    for (int v=0; v<nodecount(); v++) {
        if (disabled[v]) continue;
        if (pm[v].nlanes == 0 or pm[v].levels[0] != TOP_SENTINEL) {
            if (owner(v) != player) {
                if (lift(v, -1, getStrategy()[v], player)) {
                    logger << "error: " << v << " is not progressive!" << std::endl;
                    THROW_ERROR("measure increased during strategy extraction");
                }
            }
        }
    }

    if (trace) {
        for (int v=0; v<nodecount(); v++) {
            if (disabled[v]) continue;

            logger << "\033[1m" << label_vertex(v) << (owner(v)?" (odd)":" (even)") << "\033[m:";
            stream_pm(logger, v);

            if (pm[v].nlanes == 0 or pm[v].levels[0] != TOP_SENTINEL) {
                if (owner(v) != player) {
                    logger << " => " << label_vertex(getStrategy(v));
                }
            }

            logger << std::endl;
        }
    }

    /**
     * Mark solved.
     */

    for (int v=0; v<nodecount(); v++) {
        if (disabled[v]) continue;
        if (pm[v].nlanes == 0 or pm[v].levels[0] != TOP_SENTINEL) Solver::solve(v, 1-player, getStrategy(v));
    }

    Solver::flush();
}

void
STRPM_SIMDSolver::run()
{
    // One lane per nonempty level, one leading bit per 8-bit string.
    constexpr int k_repr = 8 + 1;
    constexpr int t_repr = 8 - 1;
    if (priority(nodecount()-1) / 2 + 1 < TOP_SENTINEL) {
        Q.resize(nodecount());
        dirty.resize(nodecount());
        search(k_repr, t_repr);
    }

    if (!disabled.all()) {
        logger << "strpm-simd exhausted representable parameters (k <= " << k_repr
               << ", t <= " << t_repr << ") with " << nodecount() - disabled.count()
               << " vertices unsolved; falling back to tangle learning." << std::endl;
        finish_with<TLSolver>();
    }
}

}
