using Distributed

# Auto-promote: a single-process run gets one worker, so that the master process
# never processes scenes. An XRTM exit(1) in a bad scene then cannot kill the
# session. Opt out with ACOS_NO_AUTOPROMOTE=1.
if nprocs() == 1 && !haskey(ENV, "ACOS_NO_AUTOPROMOTE")
    addprocs(1)
end

# Check to see if XRTM_PATH is set.
if !haskey(ENV, "XRTM_PATH")
    @error "This application needs the XRTM radiative transfer library!"
    error("Environment variable XRTM_PATH must be set!")
end


# We have to make sure all workers have the same command line arguments before
# we enter main.jl

@everywhere include("main.jl")

# Wrapper needed because remotecall_wait ships the return value back, and main's
# return (buffer/solver state containing C pointers) must not be serialized.
@everywhere run_main(a) = (main(a); nothing)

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
    main(ARGS; process_scenes = nprocs() == 1)
end
