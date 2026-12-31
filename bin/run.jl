using Distributed

# Check to see if XRTM_PATH is set - before launching any workers, so a bad
# environment fails fast instead of spawning a fleet that cannot work.
if !haskey(ENV, "XRTM_PATH")
    @error "This application needs the XRTM radiative transfer library!"
    error("Environment variable XRTM_PATH must be set!")
end

# Worker boot from a cold shared filesystem can exceed Distributed's 60 s default
# handshake deadline, especially when many workers start at once. Give a generous
# default here; an externally set JULIA_WORKER_TIMEOUT still wins.
ENV["JULIA_WORKER_TIMEOUT"] = get(ENV, "JULIA_WORKER_TIMEOUT", "600")

# Launcher options, consumed here and stripped from ARGS so that ArgParse in the
# application never sees them. Both `--np 15` and `--np=15` forms are accepted.
function take_flag(name::String, default::Int)
    i = findfirst(==(name), ARGS)
    if !isnothing(i)
        i != lastindex(ARGS) || error("$name requires a value")
        val = parse(Int, ARGS[i+1])
        deleteat!(ARGS, i:i+1)
        return val
    end
    i = findfirst(startswith("$name="), ARGS)
    if !isnothing(i)
        val = parse(Int, split(ARGS[i], '='; limit = 2)[2])
        deleteat!(ARGS, i)
        return val
    end
    return default
end

nrequested = take_flag("--np", 0)
worker_threads = take_flag("--worker-threads", Threads.nthreads())

# Launch workers here rather than via `-p`: this way the timeout above applies
# and worker threads can be set explicitly (`-p` still works, but then
# JULIA_WORKER_TIMEOUT must be exported in the shell, since those workers are
# launched before this script runs).
#
# Workers start in staggered batches: many simultaneous cold boots saturate the
# shared filesystem, which is exactly what trips the handshake timeout. The
# first batch also warms the page cache for the later ones.
function launch_workers(nrequested::Int, worker_threads::Int)
    while nrequested > 0
        batch = min(8, nrequested)
        # Cmd literal (not String): addprocs passes a String as ONE argv entry,
        # which would glue both flags together.
        addprocs(batch; exeflags = `--project=$(Base.active_project()) --threads=$(worker_threads)`)
        nrequested -= batch
        nrequested > 0 && sleep(5)
    end
end

if nrequested > 0
    @info "Launching $(nrequested) workers ($(worker_threads) thread(s) each) in staggered batches..."
    launch_workers(nrequested, worker_threads)
elseif nprocs() == 1 && !haskey(ENV, "ACOS_NO_AUTOPROMOTE")
    # Auto-promote: a single-process run gets one worker, so that the master
    # process never processes scenes. An XRTM exit(1) in a bad scene then cannot
    # kill the session.
    addprocs(1; exeflags = `--project=$(Base.active_project()) --threads=$(worker_threads)`)
end


# Load the application on all processes. Workers get the same environment as the
# master via the `--project` exeflag on `addprocs` above.
@everywhere using ACOSGoddard

# Wrapper needed because remotecall_wait ships the return value back, and main's
# return (buffer/solver state containing C pointers) must not be serialized.
@everywhere run_main(a) = (ACOSGoddard.main(a); nothing)

# Workers process the scenes under supervision: if a worker dies (e.g. XRTM calls
# exit(1) on a bad state vector), the batch survives. The lost scenes keep their
# .h5.init markers and are picked up by re-running this command.
@sync begin
    for w in workers()
        # On a single-process cluster workers() == [1] (the master counts as a
        # worker); the master then runs main directly below instead.
        w == 1 && continue
        @async begin
            try
                remotecall_wait(run_main, w, ARGS)
            catch err
                # (the [MAIN] prefix is required to pass the master's log filter)
                @error "[MAIN] Worker $w terminated; its remaining scenes are lost " *
                    "(.h5.init markers remain). Re-run this command to process them. " *
                    "Error: $(err)"
            end
        end
    end

    # Master: setup and ABSCO sharing only - never processes scenes.
    # Exception: without any worker (ACOS_NO_AUTOPROMOTE=1) the master runs the
    # legacy single-process path itself.
    # No try/catch: a setup failure (bad paths etc.) must abort the batch loudly.
    ACOSGoddard.main(ARGS; process_scenes = nprocs() == 1)
end
