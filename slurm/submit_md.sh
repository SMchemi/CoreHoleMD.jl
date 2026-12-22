#!/bin/bash
# Submit one CoreHoleMD run to Slurm.
#
#   submit_md.sh <partition> <ncpu> <input.toml> [more sbatch options ...]
#
# The job runs in the directory of <input.toml> and writes aimd.<name>.<jobid>.out/.err
# there. ORCA gets <ncpu> processes through {{nprocs}} in the template unless the input
# sets [orca] nprocs. Julia itself runs on one thread; ORCA does the heavy work.
set -euo pipefail

if [ $# -lt 3 ]; then
    echo "usage: $0 <partition> <ncpu> <input.toml> [more sbatch options ...]" >&2
    exit 1
fi
partition=$1
ncpu=$2
[ -f "$3" ] || { echo "input file not found: $3" >&2; exit 1; }
input=$(readlink -f "$3")
shift 3

aimd_dir=$(dirname "$(dirname "$(readlink -f "$0")")")
rundir=$(dirname "$input")
name=$(basename "$input" .toml)
julia_bin=${JULIA:-$(command -v julia)}

sbatch -p "$partition" -N 1 -n "$ncpu" -J "aimd.$name" -D "$rundir" \
       -o "aimd.$name.%j.out" -e "aimd.$name.%j.err" "$@" <<JOB
#!/bin/bash
echo "host: \$(hostname)  start: \$(date)  dir: \$(pwd)"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GKSwstype=100
"$julia_bin" --project="$aimd_dir" "$aimd_dir/run_md.jl" "$input"
echo "end: \$(date)"
JOB
