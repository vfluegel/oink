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

#include <climits>
#include <cmath>
#include <functional>
#include <queue>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_set>
#include <utility>

#include "oink/intrinsics.hpp"
#include "strpm.hpp"
#include "tl.hpp"

namespace pg {

STRPMSolver::STRPMSolver(Oink& oink, Game& game) : STRPMBase(oink, game)
{
}

STRPMSolver::~STRPMSolver()
{
}

struct RatioCompare {
    bool operator()(const std::pair<int,int>& lhs,
                    const std::pair<int,int>& rhs) const 
    {
        auto lhs_ratio = std::max(lhs.first, lhs.second)/std::min(lhs.first, lhs.second);
        auto rhs_ratio = std::max(rhs.first, rhs.second)/std::min(rhs.first, rhs.second);  
        
        return lhs_ratio > rhs_ratio;
    }
};

// Count distinct values in the non-decreasing range [first, last).
// tmp_d (the level array) is maintained non-decreasing, so a distinct-value
// count equals 1 + (number of adjacent changes) — no hash set / allocation
// needed. This replaces the per-call std::unordered_set constructions that
// previously dominated prog_tmp's allocation traffic.
static inline int
count_distinct_nondecreasing(LevVec::const_iterator first,
                             LevVec::const_iterator last)
{
    assert(std::is_sorted(first, last));
    if (first == last) return 0;
    int distinct = 1;
    for (auto it = first + 1; it != last; ++it)
        if (*it != *(it - 1)) ++distinct;
    return distinct;
}

void
STRPMSolver::to_tmp(int idx)
{
    tmp_b = pm_b[idx];
    tmp_d = pm_d[idx];
}

void
STRPMSolver::from_tmp(int idx)
{
    pm_b[idx] = tmp_b;
    pm_d[idx] = tmp_d;
}

void
STRPMSolver::to_best(int idx)
{
    best_b = pm_b[idx];
    best_d = pm_d[idx];
}

void
STRPMSolver::from_best(int idx)
{
    pm_b[idx] = best_b;
    pm_d[idx] = best_d;
}

void
STRPMSolver::tmp_to_best()
{
    best_b = tmp_b;
    best_d = tmp_d;
}

void
STRPMSolver::tmp_to_test()
{
    test_b = tmp_b;
    test_d = tmp_d;
}

/**
 * Set tmp := min { m | m ==_p tmp }
 */
void
STRPMSolver::trunc_tmp(int pindex)
{
    if (tmp_d[0] == -1) return; // already Top
    // compute the lowest pindex >= p
    // [pindex],.,...,.. => [pindex],000
    // if pindex is the bottom, then this simply "buries" the remainder
    int  i=tmp_d.size()-1;
    while (i>=0 and tmp_d[i] > pindex) i--;
    tmp_b.resize(i + 1);
    tmp_d.resize(i + 1);
    assert ((tmp_d.size() - std::unordered_set<int>(tmp_d.begin(), tmp_d.end()).size()) <= t);
}

/**
 * Helper: skip over bits until the level changes
 */
int 
STRPMSolver::skipUntilNextLevel (LevVec& curr_d, int i)
{
    while ((i == curr_d.size() - 1) || (i >= 0 && curr_d[i] == curr_d[i+1])) 
    {
        tmp_b[i] = 0;
        i --;
    }
    return i;
}

/**
 * Set tmp := min { m | m >_p tmp }
 */
void
STRPMSolver::prog_tmp(int pindex, int h)
{
    // Simple case 1: Top >_p Top
    if (tmp_d[0] == -1) return; // already Top

    bool skipLevel = false;
    int i = tmp_d.size() - 1;
#ifndef NDEBUG
    if (trace >= 2) 
    {
        logger << "Calculating successor of: ";
        for (auto &&bit : tmp_b)
        {
            logger << bit;
        }
        logger << " ";
        for (auto &&loc : tmp_d)
        {
            logger << loc;
        }
        logger << " with k = " << k << ", t = " << t << std::endl;
    logger << "Start i in " << i << std::endl;
    logger << "Skipping bits below p " << pindex << std::endl;
    }
#endif
    assert (*std::max_element(tmp_d.begin(), tmp_d.end()) < h-1);
    // skip bits "below p"
    while (i >= 0 && tmp_d[i] > pindex) 
    {
        tmp_b[i] = 0;
        i --;
    }
#ifndef NDEBUG
    if (trace >= 2) 
    {
    logger << "After skipping i is " << i << std::endl;

    logger << "Calculating NES ";
    }
#endif
    // Calculate number of Non-Empty Strings (NES): count unique values in tmp_d up until there
    int nes = count_distinct_nondecreasing(tmp_d.begin(), tmp_d.begin() + (i + 1));
    assert (nes >= 0);
#ifndef NDEBUG
    if (trace >= 2) logger << nes << std::endl;
#endif
    // Subtract the string that we currently look at (A, B only refers to strings "above")
    if (nes - 1 == k - 1) {
        // A: No next sibling on this layer
#ifndef NDEBUG
        if (trace >= 2) logger << "Skipping a level\n";
#endif
        i = skipUntilNextLevel(tmp_d, i);
    }

    while (i >= 0) {
        // check if there was a level change
        if (i == tmp_d.size()-1 or tmp_d[i] != tmp_d[i+1]) 
        {
#ifndef NDEBUG
            if (trace >= 2) logger << "Handling level change\n";
#endif
            // Calculate the Non-Leading Bits (NLB): take the complete length and subtract the number of NES (every NES has one leading bit)
            int nlb = (i + 1) - nes;
            nes --;
#ifndef NDEBUG
            if (trace >= 2) logger << "NLB " << nlb << " i " << i << " NES " << nes << std::endl;
#endif
            if (nlb < t) 
            {
#ifndef NDEBUG
                if (trace >= 2) logger <<  "Smaller than t\n";
#endif
                int new_index = std::min(i+1 == int(tmp_d.size()) ? tmp_d[i] : tmp_d[i+1] - 1, pindex);
                assert(new_index < h-1);
                i ++;

                // Either we add the one at the end of the existing string, which means we add one NLB, or we add a NES!
                bool isNewString = false;
                if (i != 0 and (i == tmp_d.size() or tmp_d[i-1] == new_index)) nlb++;
                else {
                    nes++;
                    isNewString = true;
#ifndef NDEBUG
                    if (trace >= 2) logger <<  "Appending to an empty string...\n";
#endif
                }
                
                int total_nes = std::min((nes + h - 1 - new_index), k - 1);
                if (total_nes + t > int(tmp_b.size()))
                {
                    size_t newBits = total_nes + t - tmp_d.size();
#ifndef NDEBUG
                    if (trace >= 2) logger <<  "Resizing to fit bits (" << newBits << " additional bits)\n";
#endif
                    
                    tmp_b.insert(tmp_b.end(), newBits, 0);
                    tmp_b[i] = 1;
                    for (size_t j = i; j < tmp_d.size(); j++) tmp_d[j] = new_index;
                    tmp_d.insert(tmp_d.end(), newBits, new_index);
                    i += t - nlb + 1;
                }
                else 
                {
#ifndef NDEBUG
                  if (trace >= 2) logger <<  "Adding bits\n";
#endif
                    tmp_b[i] = 1;
                    tmp_d[i] = new_index;
                    
                    int j = 1;
                    while (nlb + j <= t) 
                    {
                        tmp_b [i + j] = 0;
                        tmp_d [i + j] = new_index;
                        j ++;
                    }
                    // remember the last changed position
                    i += j;
                }
                break;
            }
            // Case B: Check if the current string is only leading bit (so all NLB are in strings 0 to r-1)
            else if (i == 0 or tmp_d[i-1] != tmp_d[i])
            {
                tmp_b[i] = 0;
                i --;
                continue;
            }
        }
        // For all following cases we know NLB == t        
        // Have to always check 0s - even when e.g. the first case applies
        if (tmp_b[i] == 0) 
        {
            if (i == 0 || tmp_d[i - 1] != tmp_d[i])
            {
#ifndef NDEBUG
                if (trace >= 2) logger << "Found a 0 in the beginning\n";
#endif
                // The 0 is either the first bit in total, or it is the first bit of that level
                int strings_after_current = count_distinct_nondecreasing(tmp_d.begin() + i, tmp_d.end());
                if (strings_after_current == (h-1) - tmp_d[i])
                {
                    // All bitstrings after the current level are non-empty, we simply move on
                    // C: No sibling on this layer
                    i --;
                    continue;
                }
                else
                {
                    // F: We have to remove one NES: The string is 01^j, so the new string would be empty
                    nes--;
                    skipLevel = true;
                }
                // We can use this level: Break out of the loop and start changing at the current i
                break;
            }
            else {
                assert (tmp_d[i - 1] == tmp_d[i]);
#ifndef NDEBUG
                if (trace >= 2) logger << "A zero in the middle!\n";
#endif
                break;
            }
        }
        else 
        {
#ifndef NDEBUG
            if (trace >= 2) logger << "start setting things to 0\n";
#endif
            // We can already start setting everything there to 0 and change where it belongs later
            tmp_b[i] = 0;
            i --;
        }
    }

    // A base case, we have reached the root: we are top
    // Special case of D
    if (i == -1) 
    {
        if (tmp_d[0] == 0)
        {
#ifndef NDEBUG
            if (trace >= 2) logger << "We are at top\n";
#endif
            tmp_d[0] = -1;
            return;
        }
        else
        {
            // Special case: There are still empty strings "left" that can be filled instead
            i = 0;
            tmp_b[i] = 1;
            // TODO: maybe find more elegant way to avoid setting the index too high as opposed to starting out one lower...
            tmp_d[i] = std::min(tmp_d[i], pindex+1) - 2;
            if (t + k - 1 > int(tmp_b.size()))
            {
                size_t newBits = t + k - 1 - tmp_d.size();
#ifndef NDEBUG
                if (trace >= 2) logger << "Vector too small, appending " << newBits << "bits\n";
#endif
                tmp_b.insert(tmp_b.end(), newBits, 0);
                for (size_t j = i; j < tmp_d.size(); j++) tmp_d[j] = tmp_d[i];
                tmp_d.insert(tmp_d.end(), newBits, tmp_d[i]);
            }
            skipLevel = true;
            nes--;
        }
    }

    // Change where the bits belong
    #ifndef NDEBUG
    if (trace >= 2)
    {
    logger << "Adjusting bit level\n";
    logger << "starting at " << i << std::endl; 
    }
    #endif
    
    // We can only fill as many NES as we have height... Too many empty strings "in the middle" = less tham k-1 strings total
    int available_nes = h - 1 - (tmp_d[(skipLevel ? i : i-1)] + 1);
    int no_of_needed_nes = std::min((k-1) - (nes+1), available_nes);
    
    if (no_of_needed_nes == 0) {
        // special case: Don't add anything, remove everything after the current position
        tmp_d.resize(i);
        tmp_b.resize(i);
    }
    else {
        int set_index = tmp_d[(skipLevel ? i : i-1)] + 1;
        // Fill up with just the next one as long as we still have bits
    #ifndef NDEBUG
        if (trace >= 2) logger << "Needed nes: " << no_of_needed_nes << ", available levels: " << available_nes << std::endl;
    #endif
        while (int(tmp_b.size()) >= i + no_of_needed_nes)
        {
            assert (i >= 0 and i < int(tmp_d.size()));
            assert(set_index < h-1);
#ifndef NDEBUG
            if (trace >= 2) logger << "Set bit " << i << " to " << set_index << std::endl;
#endif
            tmp_d[i] = set_index;
            i ++;
        }
#ifndef NDEBUG
        if (trace >= 2) logger << "Filling singles\n";
#endif
        // Now assign the rest of the bits one level a piece
        while (i < int(tmp_b.size()))
        {
            set_index ++;
#ifndef NDEBUG
            if (trace >= 2) logger << "Set bit " << i << " to " << set_index << std::endl;
#endif
            assert (set_index < h-1);
            tmp_d[i] = set_index;
            i ++;
        }
    }
    // Assert that the number of NLB is at most t
    assert ((tmp_d.size() - std::unordered_set<int>(tmp_d.begin(), tmp_d.end()).size()) <= t);
}

/**
 * Write pm to ostream.
 */
void
STRPMSolver::stream_pm(std::ostream &out, int idx)
{
    if (pm_d[idx][0] == -1) {
        out << " \033[1;33mTop\033[m";
    } else {
        out << " { ";
        int j=0;
        for (int i=0; i<h-1; i++) {
            if (i>0) out << ",";
            int c=0;
            while (j<pm_d[idx].size() and pm_d[idx][j] == i) {
                c++;
                out << pm_b[idx][j];
                j++;
            }
            if (c == 0) out << "ε";
        }
        out << " }";
    }
}

/**
 * Write tmp to ostream.
 */
void
STRPMSolver::stream_tmp(std::ostream &out, int h)
{
    if (tmp_d[0] == -1) {
        out << " \033[1;33mTop\033[m";
    } else {
        out << " { ";
        int j=0;
        for (int i=0; i<h-1; i++) {
            if (i>0) out << ",";
            int c=0;
            while (j<tmp_b.size() and tmp_d[j] == i) {
                c++;
                out << tmp_b[j];
                j++;
            }
            if (c == 0) out << "ε";
        }
        out << " }";

        /* Not sure we want to keep this
        out << " {";

        // compute value
        int i=0;
        for (int d=0; d<h; d++) {
            int val = 0;

            for (; i<tmp_b.size(); i++) {
                if (tmp_d[i] != d) {
                    // e found
                    val |= ((1 << (tmp_b.size()-i)) - 1);
                    break;
                }

                if (tmp_b[i]) val |= (1 << (tmp_b.size()-i));
            }

            logger << " " << val;
        }

        out << " }";*/
    }
}

/**
 * Write best to ostream.
 */
void
STRPMSolver::stream_best(std::ostream &out, int h)
{
    if (best_d[0] == -1) {
        out << " \033[1;33mTop\033[m";
    } else {
        out << " { ";
        int j=0;
        for (int i=0; i<h-1; i++) {
            if (i>0) out << ",";
            int c=0;
            while (j<best_b.size() and best_d[j] == i) {
                c++;
                out << best_b[j];
                j++;
            }
            if (c == 0) out << "ε";
        }
        out << " }";
    }
}

/**
 * Compare tmp and other
 * res := -1 :: tmp < other
 * res := 0  :: tmp = other
 * res := 1  :: tmp > other
 */
int
STRPMSolver::compare(int pindex, BitVec& other_b, LevVec& other_d)
{
    // cases involving Top
    if (tmp_d[0] == -1 and other_d[0] == -1) return 0;
    if (tmp_d[0] == -1) return 1;
    if (other_d[0] == -1) return -1;

    for (int i=0; i<std::max(tmp_d.size(), other_d.size()); i++) {
        if (i >= other_b.size())
        {
            return tmp_b[i] == 0 ? -1: 1;
        }
        else if (i >= tmp_b.size())
        {
            return other_b[i] == 0 ? 1 : -1;
        }
        else if (tmp_d[i] > pindex and other_d[i] > pindex) {
            // equal until pindex, return 0
            return 0;
        } else if (tmp_d[i] < other_d[i]) {
            // equal until other has [eps]
            return tmp_b[i] == 0 ? -1 : 1;
        } else if (tmp_d[i] > other_d[i]) {
            // equal until tmp has [eps]
            return other_b[i] == 0 ? 1: -1;
        } else if (tmp_b[i] < other_b[i]) {
            // equal until tmp<other
            return -1;
        } else if (tmp_b[i] > other_b[i]) {
            // equal until tmp>other
            return 1;
        }
    }
    return 0;
}

bool
STRPMSolver::lift(int v, int target, int &str, int pl)
{
    // check if already Top
    if (pm_d[v][0] == -1) return false; // already Top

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
                stream_tmp(logger, h);
                logger << " =>";
            }
#endif
        if (pl == (pr&1)) prog_tmp(pindex, h);
        //else trunc_tmp(pindex);
#ifndef NDEBUG
            if (trace >= 2) {
                stream_tmp(logger, h);
                logger << std::endl;
            }
#endif
        to_best(v);
        if (compare(pindex, best_b, best_d) > 0) {
            from_tmp(v);
#ifndef NDEBUG
            if (trace >= 1) {
                logger << "\033[32;1mnew measure\033[m of \033[36;1m" << label_vertex(v) << "\033[m:";
                stream_tmp(logger, h);
                logger << " (to " << label_vertex(target) << ")\n";
            }
#endif
            return true;
        } else {
            return false;
        }
    }

    // compute best measure
    bool first = true;
    for (auto curedge = outs(v); *curedge != -1; curedge++) {
        int to = *curedge;
        if (disabled[to]) continue;
        to_tmp(to);
#ifndef NDEBUG
        if (trace >= 2) {
            logger << "to successor " << label_vertex(to) << " from";
            stream_tmp(logger, h);
            logger << " =>";
        }
#endif
        if (pl == (pr&1)) prog_tmp(pindex, h);
        //else trunc_tmp(pindex);
#ifndef NDEBUG
        if (trace >= 2) {
            stream_tmp(logger, h);
            logger << std::endl;
        }
#endif
        if (first) {
            tmp_to_best();
            str = to;
        } else if (owner(v) == pl) {
            // we want the max!
            if (compare(pindex, best_b, best_d) > 0) {
                tmp_to_best();
                str = to;
            }
        } else {
            // we want the min!
            if (compare(pindex, best_b, best_d) < 0) {
                tmp_to_best();
                str = to;
            }
        }
        first = false;
    }

    // set best to pm if higher
    to_tmp(v);
    if (compare(pindex, best_b, best_d) < 0) {
#ifndef NDEBUG
        if (trace >= 1) {
            logger << "\033[1;32mnew measure\033[m of \033[36;1m" << label_vertex(v) << "\033[m:";
            stream_best(logger, h);
            logger << " (to " << label_vertex(str) << ")\n";
        }
#endif
        from_best(v);
        return true;
    } else {
        return false;
    }
}

// The binomial C(t + k - 2, k + 2) vanishes below four bits.
static double approx_log_size(int k, int t, int h)
{
    const double log_binom = std::lgamma(t + k - 1) - std::lgamma(k + 3) - std::lgamma(t - 3);
    const double levels = k - 1;
    const double approximation = levels * (std::log((h - 1) / levels) + 1)
        - std::log(2 * std::acos(-1.0) * levels) / 2 - levels * levels / (2.0 * (h - 1));
    return (k + t) * std::log(2.0) + log_binom + approximation;
}

using TreeSizes = std::vector<std::vector<double>>;

static TreeSizes tree_sizes(int k_max, int t_max, int height, bool approximate)
{
    // U and V have one leaf at t = 0, as does U at k = 1.
    TreeSizes u(k_max + 1, std::vector<double>(t_max + 1, 1));
    const int exact = approximate ? std::min(t_max, 3) : t_max;
    for (int h = 2; h <= height; ++h) {
        // Descending k keeps U(k-1,t,h-1) available while overwriting U(k,t,h-1).
        for (int k = std::min(h, k_max); k >= 2; --k) {
            double v = 1;
            for (int t = 1; t <= exact; ++t) {
                v = 2 * v + u[k-1][t];
                u[k][t] = h == k ? v : 2 * v + u[k][t];
            }
        }
    }
    if (approximate) {
        for (int k = 1; k <= k_max; ++k) {
            for (int t = 1; t <= t_max; ++t) {
                u[k][t] = k == 1 || t <= exact ? std::log(u[k][t]) : approx_log_size(k, t, height);
            }
        }
    }
    return u;
}

void
STRPMSolver::run(int t_val, int k_val, int depth, int player)
{
    t = t_val;
    h = depth + 1;
    k = k_val;
    lift_count = lift_attempt = 0;

#ifndef NDEBUG
    logger << "Strahler-tree parameters for player " << player << ": k = " << k << ", t = " << t << ", h = " << h << std::endl;
#endif

    // initialize progress measures - Every node is set to the smallest leaf in the tree
    pm_b = std::vector<BitVec> (nodecount(), BitVec(k-1+t, 0));
    LevVec initial_d (k-1+t, 0);
    for (size_t i = t + 1; i < initial_d.size(); i++)
    {
        initial_d[i] = initial_d[i-1] + 1;
    }
    pm_d = std::vector<LevVec> (nodecount(), initial_d);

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
        if (pm_d[v][0] != -1) {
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

            if (pm_d[v][0] != -1) {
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
        if (pm_d[v][0] != -1) Solver::solve(v, 1-player, getStrategy(v));
    }

    Solver::flush();
}

bool
STRPMBase::parseOptions(std::string& options)
{
    std::istringstream input(options);
    std::string option;
    while (std::getline(input, option, ',')) {
        if (option == "no-shaving") always_reset = true;
        else if (option == "ratio") order = Order::Ratio;
        else if (option == "approx") order = Order::Approx;
        else if (option == "size") order = Order::Size;
        else {
            logger << "Unknown Strahler option: " << option << std::endl;
            return false;
        }
    }
    return true;
}

void
STRPMBase::search(int max_k, int max_t)
{
    const int max_prio = priority(nodecount()-1);
    const int h0 = max_prio / 2 + 1;
    const int h1 = max_prio / 2 + (max_prio & 1);
    const int bits = 63 - intrinsics::countl_zero64(nodecount());
    // The host tree also contains the root above the priority levels.
    const int height = std::max(h0, h1) + 1;
    const int k_max = std::min({bits + 2, height, max_k});
    const int t_max = std::min(std::max(1, bits), max_t);

    using Pair = std::pair<int, int>;
    TreeSizes sizes;
    auto compare = [&](Pair lhs, Pair rhs) {
        if (order != Order::Ratio) {
            if (sizes.empty()) sizes = tree_sizes(k_max, t_max, height, order == Order::Approx);
            return sizes[lhs.first][lhs.second] > sizes[rhs.first][rhs.second];
        }
        // Try pairs that fit both heights before growing only the even tree.
        if ((lhs.first > h1 + 1) != (rhs.first > h1 + 1)) return lhs.first > h1 + 1;
        return RatioCompare{}(lhs, rhs);
    };
    std::priority_queue<Pair, std::vector<Pair>, decltype(compare)> pq(compare);
    std::set<Pair> tried;
    auto enqueue = [&](Pair pair) {
        if (pair.first <= k_max && pair.second <= t_max && tried.insert(pair).second)
            pq.push(pair);
    };
    enqueue({1, 1});

    std::set<std::tuple<int, int, int>> stalled;
    auto trial = [&](int player, Pair pair) {
        const int depth = player ? h1 : h0;
        const int k = std::min(pair.first, depth + 1);
        const int t = pair.second;
        if (!stalled.emplace(player, k, t).second) return std::size_t{0};
        const auto before = disabled.count();
        run(t, k, depth, player);
        const auto after = disabled.count();
        if (trace) logger << "Trial " << player << " k = " << k << ", t = " << t
                          << " solved " << after - before << std::endl;
        if (disabled.all()) logger << "Solved with k = " << k << ", t = " << t << std::endl;
        if (after != before) stalled.clear();
        return after - before;
    };
    auto trial_pair = [&](Pair pair) {
        auto solved = trial(1, pair);
        if (!disabled.all()) solved += trial(0, pair);
        return solved;
    };

    std::function<void()> restore;
    if (always_reset) restore = save_state();
    Pair deferred{};
    while (!pq.empty()) {
        auto [k, t] = pq.top();
        pq.pop();
        const auto solved = trial_pair({k, t});
        if (disabled.all()) return;
        if (!always_reset && k > 1 && solved) {
            if (deferred.first == k && deferred.second < t) {
                // Shaving at the larger budget can make the cheaper pair productive again.
                while (trial_pair(deferred)) {
                    if (disabled.all()) return;
                }
            }
            deferred = {k, t};
        }
        enqueue({k+1, t});
        // A one-branch host is independent of the bit budget.
        if (k > 1) enqueue({k, t+1});
        if (restore && !pq.empty()) {
            restore();
            stalled.clear();
        }
    }

    // With no new pairs left, exhaust the largest measure on the residual.
    if (!always_reset) {
        while (trial_pair({k_max, t_max})) {
            if (disabled.all()) return;
        }
    }
}

void
STRPMSolver::run()
{
    Q.resize(nodecount());
    dirty.resize(nodecount());
    unstable.resize(nodecount());
    search(INT_MAX, INT_MAX);
    if (!disabled.all()) {
        logger << "strpm exhausted its search with " << nodecount() - disabled.count()
               << " vertices unsolved; falling back to tangle learning." << std::endl;
        finish_with<TLSolver>();
    }
}

}
