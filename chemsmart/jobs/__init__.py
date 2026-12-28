"""Shared constants for job runners and batch execution."""

OPENMP_THREAD_ENV_VARS = ("OMP_NUM_THREADS",)

BLAS_THREAD_ENV_VARS = (
    *OPENMP_THREAD_ENV_VARS,
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
)

PYSCF_THREAD_ENV_VARS = (
    *BLAS_THREAD_ENV_VARS,
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)

# Allocation-level SLURM variables that conflict with per-task ``srun --exact``
# step flags (e.g. ``SLURM_NTASKS_PER_NODE=128`` vs ``--nodes=1 --ntasks=1``).
SLURM_STEP_INHERITED_ENV_VARS = frozenset(
    {
        "SLURM_NTASKS_PER_NODE",
        "SLURM_NTASKS",
        "SLURM_NPROCS",
        "SLURM_CPUS_PER_TASK",
        "SLURM_MEM_PER_NODE",
        "SLURM_MEM_PER_CPU",
    }
)

# Remote launchers that concatenate arguments into a remote shell command,
# so those arguments must be shell-quoted.
SHELL_LAUNCHERS = frozenset({"ssh", "pbs_tmrsh", "rsh"})
