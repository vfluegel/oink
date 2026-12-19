# SPDX-License-Identifier: Apache-2.0
set(game "${CMAKE_CURRENT_BINARY_DIR}/${CASE}-${SOLVER}.pg")
if(CASE STREQUAL "MixedCycles")
    file(WRITE "${game}" "parity 4;\n0 0 0 1;\n1 1 1 0;\n2 1 1 3;\n3 2 0 2;\n")
    set(options -t)
    set(expected "Trial 1 k = 2, t = 1 solved 2.*Trial 0 k = 2, t = 1 solved 2")
elseif(CASE STREQUAL "Retry24" OR CASE STREQUAL "Retry16")
    set(game "${CMAKE_CURRENT_LIST_DIR}/strpm/${CASE}.pg")
    set(options -t)
    set(expected "Solved with k = 2, t = 1")
    if(CASE STREQUAL "Retry24")
        set(expected_trials
            "Trial 1 k = 1, t = 1 solved 3"
            "Trial 0 k = 1, t = 1 solved 2"
            "Trial 1 k = 2, t = 1 solved 2"
            "Trial 0 k = 2, t = 1 solved 0"
            "Trial 1 k = 2, t = 2 solved 15"
            "Trial 0 k = 2, t = 2 solved 0"
            "Trial 1 k = 2, t = 1 solved 2")
    else()
        set(expected_trials
            "Trial 1 k = 1, t = 1 solved 1"
            "Trial 0 k = 1, t = 1 solved 0"
            "Trial 1 k = 2, t = 1 solved 3"
            "Trial 0 k = 2, t = 1 solved 0"
            "Trial 1 k = 2, t = 2 solved 9"
            "Trial 0 k = 2, t = 2 solved 0"
            "Trial 1 k = 2, t = 1 solved 3")
    endif()
elseif(CASE STREQUAL "RootCap")
    file(WRITE "${game}" "parity 2;\n0 1 0 1;\n1 0 1 0;\n")
    set(expected "Solved with k = 2, t = 1")
elseif(CASE STREQUAL "ForcedCycle300")
    set(cycle "parity 300;\n0 1 0 1;\n")
    foreach(v RANGE 1 299)
        math(EXPR next "(${v} + 1) % 300")
        string(APPEND cycle "${v} 0 0 ${next};\n")
    endforeach()
    file(WRITE "${game}" "${cycle}")
    if(SOLVER STREQUAL "strpm-simd")
        set(options -t)
        string(CONCAT expected "Trial 1 k = 2, t = 7 solved 0.*"
                               "Trial 0 k = 2, t = 7 solved 0.*"
                               "300 vertices unsolved; falling back to tangle learning")
    elseif(SOLVER STREQUAL "strpm")
        set(expected "Solved with k = 2, t = 8")
    else()
        set(expected "solved with .*max l 8")
    endif()
elseif(CASE STREQUAL "ApproxOrder")
    # Both (2,2) and (3,1) solve vb032. The smaller tree must win.
    set(game "${CMAKE_CURRENT_LIST_DIR}/../tests/vb032")
    set(options -t -c approx,no-shaving)
    set(expected "Solved with k = 2, t = 2")
else()
    message(FATAL_ERROR "Unknown test ${CASE}")
endif()

execute_process(
    COMMAND "${OINK}" --${SOLVER} --no --verify -w -1 ${options} "${game}"
    RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE errors
)
if(NOT result STREQUAL "0" OR NOT output MATCHES "${expected}.*solution verified")
    message(FATAL_ERROR "${CASE} with ${SOLVER} failed (${result}):\n${output}${errors}")
endif()
if(expected_trials)
    string(REGEX MATCHALL "Trial [01] k = [0-9]+, t = [0-9]+ solved [0-9]+" trials "${output}")
    if(NOT trials STREQUAL expected_trials)
        message(FATAL_ERROR "${CASE} with ${SOLVER} took unexpected passes:\n${trials}")
    endif()
endif()
if(output MATCHES "falling back" AND NOT expected MATCHES "falling back")
    message(FATAL_ERROR "${CASE} with ${SOLVER} required a direct solve:\n${output}")
endif()
if(output MATCHES "Trial [01] k = 1, t = 2 ")
    message(FATAL_ERROR "${SOLVER} repeated the one-branch host:\n${output}")
endif()
