# Sourced by the job scripts, from the Crafts.jl folder.

# The commit checked out, and whether there are uncommitted changes, from git, or, where git is not installed,
# as on some compute nodes, from .git: HEAD, then the branch it names, loose or packed.
commit() {
    if command -v git >/dev/null; then
        echo "$(git rev-parse --short HEAD)$([ -n "$(git status --porcelain)" ] && echo ', with uncommitted changes')"
        return
    fi
    local head ref
    head=$(cat .git/HEAD)
    if [[ $head == ref:* ]]; then
        ref=${head#ref: }
        head=$(cat ".git/$ref" 2>/dev/null || awk -v r="$ref" '$2 == r {print $1}' .git/packed-refs)
    fi
    echo "${head:0:7} (git is not installed here, so uncommitted changes are not checked)"
}

# One Julia thread per CPU the job can use, which can be fewer than it reserved, as with --hint=nomultithread
# on nodes with two threads per core. nproc would count OMP_NUM_THREADS instead.
usable_cpus() {
    env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc
}
