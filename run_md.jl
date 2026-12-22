# run_md.jl -- command-line entry point
#
#   julia --project=<CoreHoleMD dir> <CoreHoleMD dir>/run_md.jl md.toml
#
# Paths inside md.toml are relative to md.toml, so this can be started from any directory.
# Under Slurm use slurm/submit_md.sh, which does this for you.

using CoreHoleMD

exit(CoreHoleMD.main(ARGS))
