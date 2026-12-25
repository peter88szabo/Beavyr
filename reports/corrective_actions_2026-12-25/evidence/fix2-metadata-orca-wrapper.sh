#!/usr/bin/env bash
set -u

real_orca=/home/peter/Programs/orca_6_1_1_linux_x86-64_shared_openmpi418/orca
preserve=/home/peter/DevCode/Beavyr/target/fix2-capability-orca-native

"$real_orca" "$@"
status=$?

/usr/bin/mkdir -p "$preserve"
for file in orca_job.inp orca_job.out orca_job.hess orca_job.xyz orca_job_trj.xyz orca_job.engrad orca.stderr; do
    if [ -f "$file" ]; then
        /usr/bin/cp -p -- "$file" "$preserve/$file"
    fi
done

exit "$status"
