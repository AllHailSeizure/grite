# Native CLI interruption, byte-exact recovery, source/config/build identity,
# torn writes, malformed ranges and independent controls. Also installed CLI.
string(RANDOM LENGTH 12 ALPHABET "abcdefghijklmnopqrstuvwxyz0123456789" suffix)
set(ckroot "${CMAKE_CURRENT_BINARY_DIR}/grite_checkpoint_${suffix}")
file(MAKE_DIRECTORY "${ckroot}/work" "${ckroot}/fresh work")

function(ck_run expected stdout_var)
    execute_process(COMMAND "${GRITE_EXE}" ${ARGN}
        WORKING_DIRECTORY "${ckroot}/fresh work"
        RESULT_VARIABLE status OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
    if(NOT status EQUAL expected)
        message(FATAL_ERROR "checkpoint expected ${expected} got ${status}: ${stderr}")
    endif()
    if(NOT expected EQUAL 0 AND NOT stdout STREQUAL "")
        message(FATAL_ERROR "failed/incomplete checkpoint emitted partial stdout")
    endif()
    set(${stdout_var} "${stdout}" PARENT_SCOPE)
endfunction()

function(ck_reject regex)
    execute_process(COMMAND "${GRITE_EXE}" ${ARGN}
        WORKING_DIRECTORY "${ckroot}/fresh work"
        RESULT_VARIABLE status OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
    if(status EQUAL 0 OR NOT stdout STREQUAL "" OR NOT stderr MATCHES "${regex}")
        message(FATAL_ERROR "checkpoint rejection failed: ${status}: ${stderr} (expected ${regex})")
    endif()
endfunction()

set(gold_opts gold --test 1 --size 3 --workers 2)
set(plan "${ckroot}/paired validation.json")
file(WRITE "${plan}" [=[{"schema_version":1,"controls":[{"command":"gold","test":1,"size":3,"workers":2,"n-sub":1},{"command":"gold","test":1,"size":3,"workers":2,"n-sub":2}],"gate":"byte-exact uninterrupted vs resume for each control"}]=])
file(SHA256 "${plan}" plan_hash)
file(SHA256 "${GRITE_EXE}" engine_hash)
# Two independent controls, frozen before any output is examined. Acceptance is
# exact equality between uninterrupted and resumed result for EACH control;
# no scientific cross-control tolerance is introduced by checkpointing.
foreach(sub 1 2)
    set(opts ${gold_opts} --n-sub ${sub})
    ck_run(0 direct ${opts})
    set(ck "${ckroot}/work/control ${sub}")
    ck_run(4 unused ${opts} --checkpoint-dir "${ck}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}"
        --checkpoint-limit-batches 2)
    if(NOT EXISTS "${ck}/batch-0-2.dat" OR NOT EXISTS "${ck}/batch-2-4.dat"
       OR EXISTS "${ck}/batch-4-6.dat")
        message(FATAL_ERROR "bounded incomplete run did not commit exactly four rays")
    endif()
    # Save checksums and copy to a clean tree, then relocate the original out
    # of the resume path. This is a real persisted subset of the native render.
    file(READ "${ck}/manifest.dat" manifest_text)
    if(NOT manifest_text MATCHES "validation_plan_sha25664:${plan_hash}" OR
       NOT manifest_text MATCHES "engine_sha25664:${engine_hash}")
        message(FATAL_ERROR "manifest missing actual plan/build digest")
    endif()
    file(SHA256 "${ck}/manifest.dat" manifest_hash)
    file(SHA256 "${ck}/batch-0-2.dat" first_hash)
    file(SHA256 "${ck}/batch-2-4.dat" second_hash)
    file(COPY "${ck}" DESTINATION "${ckroot}/fresh work")
    set(restored "${ckroot}/fresh work/control ${sub}")
    file(RENAME "${ck}" "${ckroot}/work/retired ${sub}")
    file(SHA256 "${restored}/manifest.dat" copy_manifest_hash)
    file(SHA256 "${restored}/batch-0-2.dat" copy_first_hash)
    file(SHA256 "${restored}/batch-2-4.dat" copy_second_hash)
    if(NOT manifest_hash STREQUAL copy_manifest_hash OR
       NOT first_hash STREQUAL copy_first_hash OR NOT second_hash STREQUAL copy_second_hash)
        message(FATAL_ERROR "checkpoint backup hash mismatch")
    endif()
    # Represent termination during the next batch's write. Pending bytes cannot
    # certify even a single ray; restart recomputes that entire batch.
    file(MAKE_DIRECTORY "${restored}/batch-4-6.dat.pending")
    ck_reject("not a regular file" ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2
        --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
    file(REMOVE_RECURSE "${restored}/batch-4-6.dat.pending")
    file(WRITE "${restored}/batch-4-6.dat.pending" "truncated")
    # POSIX link publication can leave both names (including for the manifest)
    # if the process dies between link/sync and unlink. Never count a pending
    # manifest itself, but accept coexistence with a verified committed one.
    configure_file("${restored}/manifest.dat" "${restored}/manifest.dat.pending" COPYONLY)
    ck_run(0 resumed ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
    if(NOT direct STREQUAL resumed)
        message(FATAL_ERROR "resumed native Gold control ${sub} differs from uninterrupted")
    endif()
    file(SHA256 "${restored}/batch-0-2.dat" first_after)
    file(SHA256 "${restored}/batch-2-4.dat" second_after)
    if(NOT first_hash STREQUAL first_after OR NOT second_hash STREQUAL second_after OR
       EXISTS "${restored}/batch-4-6.dat.pending")
        message(FATAL_ERROR "committed batch rewritten or pending batch not replaced")
    endif()
    ck_run(0 completed ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
    if(NOT direct STREQUAL completed)
        message(FATAL_ERROR "completed checkpoint replay differs")
    endif()
endforeach()
set(restored "${ckroot}/fresh work/control 1")
set(opts ${gold_opts} --n-sub 1)
file(READ "${plan}" original_plan)
file(APPEND "${plan}" " ")
ck_reject("manifest mismatch" ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
file(WRITE "${plan}" "${original_plan}")
ck_reject("manifest mismatch" ${gold_opts} --n-sub 2 --checkpoint-dir "${restored}"
    --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
ck_reject("manifest mismatch" ${opts} --checkpoint-dir "${restored}"
    --checkpoint-batch-rays 3 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
ck_reject("empty checkpoint directory" ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}")
ck_reject("unsupported" trace --r 10 --checkpoint-dir "${ckroot}/unused")
file(MAKE_DIRECTORY "${ckroot}/only pending manifest")
configure_file("${restored}/manifest.dat" "${ckroot}/only pending manifest/manifest.dat.pending" COPYONLY)
ck_reject("missing checkpoint manifest" ${opts} --checkpoint-dir "${ckroot}/only pending manifest"
    --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
# Recompute a valid payload checksum after swapping an index: structure must be
# checked as well as the digest, not just trusted because the hash matches.
file(READ "${restored}/batch-0-2.dat" original_batch)
file(APPEND "${restored}/batch-0-2.dat" "bad")
ck_reject("checksum mismatch" ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
string(REGEX REPLACE "^(GRITE-RAY-BATCH-1\n[0-9a-f]+\n0 2\n)[0-9a-f]+\n(.*)$" "\\1" batch_header "${original_batch}")
string(REGEX REPLACE "^GRITE-RAY-BATCH-1\n[0-9a-f]+\n0 2\n[0-9a-f]+\n" "" original_payload "${original_batch}")
string(REGEX REPLACE "^0 " "1 " duplicate_payload "${original_payload}")
string(SHA256 duplicate_hash "${duplicate_payload}")
file(CONFIGURE OUTPUT "${restored}/batch-0-2.dat" CONTENT "${batch_header}${duplicate_hash}\n${duplicate_payload}" @ONLY NEWLINE_STYLE UNIX)
ck_reject("duplicate or out-of-order" ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
file(CONFIGURE OUTPUT "${restored}/batch-0-2.dat" CONTENT "${original_batch}" @ONLY NEWLINE_STYLE UNIX)
file(RENAME "${restored}/batch-2-4.dat" "${ckroot}/work/deleted-batch")
ck_reject("missing batch before" ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
file(RENAME "${ckroot}/work/deleted-batch" "${restored}/batch-2-4.dat")
file(WRITE "${restored}/batch-1-3.dat" "overlap")
ck_reject("unexpected batch" ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
file(REMOVE "${restored}/batch-1-3.dat")
file(READ "${restored}/manifest.dat" original_manifest)
string(REPLACE "GRITE-CHECKPOINT-1" "GRITE-CHECKPOINT-2" invalid_manifest "${original_manifest}")
file(CONFIGURE OUTPUT "${restored}/manifest.dat" CONTENT "${invalid_manifest}" @ONLY NEWLINE_STYLE UNIX)
ck_reject("manifest mismatch" ${opts} --checkpoint-dir "${restored}" --checkpoint-batch-rays 2 --checkpoint-validation-plan "${plan}" --checkpoint-mode resume)
file(CONFIGURE OUTPUT "${restored}/manifest.dat" CONTENT "${original_manifest}" @ONLY NEWLINE_STYLE UNIX)
# Storage failure before any batch becomes completed; no partial output.
file(WRITE "${ckroot}/not a directory" "file")
ck_reject("checkpoint" ${opts} --checkpoint-dir "${ckroot}/not a directory")
# Direct directions file: exact consumed bytes, including harmless whitespace,
# must preserve identity. Resolved escaped/captured output including nulls.
set(directions "${ckroot}/rays with spaces.txt")
file(WRITE "${directions}" "1 0 0\n-1 0 0\n1 1 0\n")
set(opts_trace trace-batch --r 10 --directions "${directions}" --workers 2)
set(dir_trace "${ckroot}/trace checkpoint")
ck_run(0 direct ${opts_trace})
ck_run(4 unused ${opts_trace} --checkpoint-dir "${dir_trace}" --checkpoint-batch-rays 1 --checkpoint-limit-batches 1)
file(WRITE "${directions}" "1 0 0 \n-1 0 0\n1 1 0\n")
ck_reject("manifest mismatch" ${opts_trace} --checkpoint-dir "${dir_trace}" --checkpoint-batch-rays 1 --checkpoint-mode resume)
file(WRITE "${directions}" "1 0 0\n-1 0 0\n1 1 0\n")
ck_run(0 resumed ${opts_trace} --checkpoint-dir "${dir_trace}" --checkpoint-batch-rays 1 --checkpoint-mode resume)
if(NOT direct STREQUAL resumed)
    message(FATAL_ERROR "trace recovery differs")
endif()
# An unresolved trace and a physically unsupported polarized transfer must
# not publish a batch or emit a partial successful image.
set(failed "${ckroot}/failed trace")
ck_reject("unresolved trace" trace-batch --r 10 --directions "${directions}" --nfev-max 1
    --checkpoint-dir "${failed}" --checkpoint-batch-rays 1)
file(GLOB failed_batches "${failed}/batch-*.dat")
if(failed_batches)
    message(FATAL_ERROR "unresolved trace saved a completed batch")
endif()
set(failed "${ckroot}/failed polarized")
ck_reject("unsupported polarized thermal fit domain" polarized-riaf --size 2 --r-g-cm 1e14
    --nu-hz 2.3e11 --camera-radius-m 100 --fov-m 20 --checkpoint-dir "${failed}" --checkpoint-batch-rays 4)
file(GLOB failed_batches "${failed}/batch-*.dat")
if(failed_batches)
    message(FATAL_ERROR "unresolved polarized transfer saved a completed batch")
endif()
set(opts_disc polarized-thin-disc --size 2 --workers 1)
set(opts_riaf riaf --size 2 --r-g-cm 1e14 --nu-hz 2.3e11 --camera-radius-m 100 --fov-m 20)
# Vacuum-only rays exercise the polarized volumetric codec without claiming
# a thermal model domain that the native physics rejects.
set(opts_pol polarized-riaf --size 2 --r-g-cm 1e14 --nu-hz 2.3e11 --camera-radius-m 100 --fov-m 30 --r-max 3)
foreach(kind disc riaf pol)
    set(dir "${ckroot}/${kind} checkpoint")
    ck_run(0 direct ${opts_${kind}})
    ck_run(4 unused ${opts_${kind}} --checkpoint-dir "${dir}" --checkpoint-batch-rays 1 --checkpoint-limit-batches 2)
    ck_run(0 resumed ${opts_${kind}} --checkpoint-dir "${dir}" --checkpoint-batch-rays 1 --checkpoint-mode resume)
    if(NOT direct STREQUAL resumed)
        message(FATAL_ERROR "${kind} recovery differs")
    endif()
endforeach()
file(REMOVE_RECURSE "${ckroot}")
message(STATUS "GRITE checkpoint interruption, exact recovery and rejection controls passed")
