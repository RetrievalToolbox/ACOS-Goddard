module ACOSGoddard

# The retrieval toolkit - every function you use with a RE.xxx is from there
# Any other function is either from a third-party module or from this repo.
using RetrievalToolbox
const RE = RetrievalToolbox

using ArgParse
using Dates
using Distributed # needed for batch processing with shared memory
using DocStringExtensions
using HDF5
using Interpolations
using LinearAlgebra
using Logging, LoggingExtras
using LoopVectorization
using Printf
using ProgressMeter
using Statistics
using StatsBase
using Unitful
using TimerOutputs


# Directory with the static data files that ship with the application
const EXAMPLE_DATA = joinpath(pkgdir(ACOSGoddard), "example_data")

# Functions to read in data
include("io.jl")
# Function to create a state vector
include("state_vector.jl")
# Function that processes a scenen through the inversion algorithm
include("process_scene.jl")
# Forward model
include("forward_model.jl")
# Non-uniform sampling
include("NUS.jl")
# Routines to process the results
include("collect_results.jl")
# This is where the cmdline arguments are processed
include("args.jl")

export main, julia_main

"""
Splits a vector into near-equal chunks. If the vector is shorter than the number of
workers, then empty sub-lists will be returned.
"""
function distribute_work(arr, nsub = nprocs())

    chunk_size = div(length(arr), nsub)
    remainder = length(arr) % nsub

    return [arr[i*chunk_size + 1 + min(i, remainder):(i+1)*chunk_size + min(i+1, remainder)]
            for i in 0:nsub-1]
end

#=
    Shared ABSCO hand-off (multi-processing only)

    The root process loads the ABSCO tables into SharedArrays and publishes the
    dictionary here; workers pull a reference with `remotecall_fetch`. SharedArrays
    serialize as shared-memory handles, so the coefficient arrays are never copied
    over the wire. The Event latches, so a fetch that reaches the root before or
    after the publish is handled identically: the handler simply blocks until the
    root is done loading.
=#

# Runtime state - recreated on every process in `__init__` so that nothing
# process-dependent gets baked into the precompilation cache.
function __init__()
    global ABSCOS_SHARED = Ref{Any}()
    global ABSCOS_READY = Base.Event()
end

get_shared_abscos() = (wait(ABSCOS_READY); ABSCOS_SHARED[])

#=
    Global variables
=#

# Number of pressure levels on the retrieval grid
const N_RT_lev = 20
# What number type we use (keep this Float64)
#=
    Note - for flexibility, RetrievalToolbox does not use many explicit Float64 variables
    or arrays. Users could thus, in theory, write a retrieval application that makes use
    of mostly Float32 to save memory. XRTM, however, explicitly requires Float64s in many
    functions, hence we have no choice but to leave this as Float64 for the time being.
=#
const my_type = Float64

# During multi-processing, let us reduce the number of log messages printed out
multi_filter(log_args) = startswith(log_args.message, "[MAIN]")

function _setup_logging()
    global_logger(ConsoleLogger(stderr, Logging.Info))
    # Reduce log messages only when more than one process handles scenes (a single
    # scene-processing process produces no interleaved spam, so keep it verbose)
    if nworkers() > 1
        global_logger(ActiveFilteredLogger(multi_filter, global_logger()))
    end
end

function main(ARGS_in; process_scenes::Bool = true)

    # Set up logging on this process (depends on the process topology, hence not
    # done at module load time)
    _setup_logging()

    #=
        Prepare the paths that contain the input data
    =#

    # Parse the command line arguments into a dictionary
    args = parse_commandline(ARGS_in)

    # Check if we have a sounding ID list AND a single sounding ID
    if !isempty(args["sounding_id"]) & !isnothing(args["sounding_id_list"])
        @error "Cannot have both `sounding_id` and `sounding_id_list`!"
        exit(1)
    elseif isempty(args["sounding_id"]) & isnothing(args["sounding_id_list"])
        @error "Must have either `sounding_id` or `sounding_id_list`!"
        exit(1)
    end

    if !isempty(args["sounding_id"])
        sounding_id_list = args["sounding_id"] # these are already integers
    else
        # Parse the sounding ID list
        sounding_id_list_txt = readlines(args["sounding_id_list"])
        # This needs to be parsed into integers
        sounding_id_list = parse.(Ref(Int), sounding_id_list_txt)
    end

    # Parse the spectral windows
    spec_array = [parse(Int, x) for x in split(args["spec"], ",")]

    # Which spectrometers are we processing?
    if 1 in spec_array
        @info "[MAIN] Processing O2 A-band"
    end
    if 2 in spec_array
        @info "[MAIN] Processing Weak CO2 band"
    end
    if 3 in spec_array
        @info "[MAIN] Processing Strong CO2 band"
    end

    #=
        #########################
        Create the needed objects
        #########################
        The following objects are very "read-only" from the viewpoint of the rest of the
        algorithm, hence they can be loaded once into memory *before* the sounding ID
        loop.
    =#

    # Read in spectroscopy, depending on the window configuration. We keep them in a
    # Dictionary that are accessed via a simple string so that e.g. `abscos["CO2"]` gets
    # you the CO2 absco.

    #=
        The ABSCO tables are a large chunk of the total memory usage in this
        application. We thus let only the root process read them into memory, and
        then share the reference with all workers (see `ABSCOS_SHARED` above). This
        is possible, because the ABSCOSpectroscopy4D objects all accept SharedArrays
        for the coefficient array. This way, we do not duplicate the array in memory,
        but ALL workers use the same memory space.
    =#

    if myid() == 1

        # Fresh publish on every main() call, so repeated runs in one session cannot
        # hand out tables with stale scale factors.
        reset(ABSCOS_READY)

        @info "[MAIN] Loading spectroscopy"

        # Generate SharedArray only if we have multi-processing..
        distributed = nprocs() > 1

        # Root creates the ABSCO dict, and loads the data..
        abscos = Dict{String, RE.AbstractSpectroscopy}()

        # Find out which ABSCO loader to use.. (this is from io.jl)
        load_spectroscopy = which_ABSCO_loader(args["o2_spec"])

        # If we use the O2 A-band, we need O2 at least
        if 1 in spec_array

            @info "[MAIN] Reading in O2 spectroscopy ..."

            abscos["O2"] = load_spectroscopy(
                # Pass the path to the ABSCO file
                args["o2_spec"],
                spectral_unit=:Wavelength,
                distributed=distributed
            )
            @info "[MAIN] ... done!"

            # Apply a user-defined spectroscopy scaling factor. This can be done to the
            # entire spectroscopic table since oxygen is only present in the A-band
            # anyway.
            # Note: scaling should only be done by ONE worker in case of distributed
            @info "[MAIN] Scaling O2 cross sections by $(args["o2_scale"])"
            abscos["O2"].cross_section[:] .*= args["o2_scale"]

        end

        # If we use either of the two CO2 bands, we need H2O and CO2
        if (2 in spec_array) | (3 in spec_array)
            @info "[MAIN] Reading in CO2 spectroscopy ..."

            # Find out which ABSCO loader to use.. (this is from io.jl)
            load_spectroscopy = which_ABSCO_loader(args["co2_spec"])

            abscos["CO2"] = load_spectroscopy(
                # Pass the path to the ABSCO file
                args["co2_spec"],
                spectral_unit=:Wavelength,
                distributed=distributed
            )
            @info "[MAIN] ... done!"

            # Apply a user-defined scale factor for CO2 spectroscopy in the weak band
            @info "[MAIN] Scaling CO2 cross sections for weak CO2 by " *
                "$(args["co2_scale_weak"])"
            idx_weak = findall(abscos["CO2"].ww * abscos["CO2"].ww_unit .< 2.0u"µm")
            idx = (idx_weak,:,:,:)

            abscos["CO2"].cross_section[idx...] .*= args["co2_scale_weak"]

            # Apply a user-defined scale factor for CO2 spectroscopy in the strong band
            @info "[MAIN] Scaling CO2 cross sections for strong CO2 by " *
                "$(args["co2_scale_strong"])"
            idx_strong = findall(abscos["CO2"].ww * abscos["CO2"].ww_unit .> 2.0u"µm")
            idx = (idx_strong,:,:,:)

            abscos["CO2"].cross_section[idx...] .*= args["co2_scale_strong"]


            @info "[MAIN] Reading in H2O spectroscopy ..."

            # Find out which ABSCO loader to use.. (this is from io.jl)
            load_spectroscopy = which_ABSCO_loader(args["h2o_spec"])

            abscos["H2O"] = load_spectroscopy(
                # Pass the path to the ABSCO file
                args["h2o_spec"],
                spectral_unit=:Wavelength,
                distributed=distributed
            )
            @info "[MAIN] ... done!"
        end

        # Publish the ABSCO dictionary for the workers and let their pending fetches
        # through, so that worker setup overlaps with the rest of the root setup.
        if nprocs() > 1
            ABSCOS_SHARED[] = abscos
            notify(ABSCOS_READY)
            yield()
        end

    else

        @info "[MAIN] waiting for ABSCO dictionary ..."
        # Pull a reference from the root (blocks until the root has finished loading).
        abscos = remotecall_fetch(get_shared_abscos, 1)
        @info "[MAIN] .. received ABSCO dictionary!"

    end # End myid() == 1

    # Setup-only processes (the master via run.jl) return here; they never enter the
    # scene loop, so an XRTM exit in a scene can never kill the ABSCO coordinator.
    if !process_scenes
        @info "[MAIN] Setup-only mode: this process will not process scenes."
        return
    end

    if nprocs() == 1
        # Legacy single-process path (from_repl*.jl): process everything here.
        @info "[MAIN] ACOS-Goddard will process N=$(length(sounding_id_list)) scenes."
    elseif myid() == 1
        # The master never processes scenes; the workers handle them all.
        @info "[MAIN] No soundings to process on this process. Exiting."
        return
    else
        # Scenes are split over the workers only. Chunk k belongs to pid k+1: pids are
        # assigned sequentially, so absolute-pid indexing is stable across processes
        # (the order of the workers() list differs between processes!).
        sounding_id_list = distribute_work(sounding_id_list, nworkers())[myid() - 1]

        if length(sounding_id_list) > 0
            @info "[MAIN] ACOS-Goddard will process N=$(length(sounding_id_list)) scenes."
        else
            @info "[MAIN] No soundings to process. Exiting."
            return
        end
    end

    # Distributed:
    # From here on, ALL processes have a valid reference to ABSCO, but thanks to the
    # SharedArray, the coefficient arrays only exist once in memory.

    #=
        For every ABSCO object, we create a new gas object. Same as the ABSCOs,
        we stick them into a dictionary that is accessed by the gas name, e.g.
        `gases["O2"]` delivers the oxygen gas object which itself uses the
        `abscos["O2"]` ABSCO table.
    =#

    gas_units = Dict(
        "O2" => Unitful.NoUnits,
        "H2O" => Unitful.percent,
        "CO2" => Unitful.ppm
        )

    gases = Dict{String, RE.GasAbsorber}()

    for (gas_name, gas_absco) in abscos
        @info "Creating gas $(gas_name) with ABSCO $(gas_absco.file_name) ..."

        gases[gas_name] = RE.GasAbsorber(
            gas_name, # Name of the gas
            gas_absco, # ABSCO object
            zeros(my_type, N_RT_lev), # Placeholder for VMR level profile
            gas_units[gas_name]
        )

        @info "... done!"
    end


    @info "Reading in solar model from $(args["solar_model"]) .. "

    if args["solar_model"][end-2:end] == ".h5"
        # Use the ACOS solar model
        solar_models = Dict(
                spec => RE.OCOHDFSolarModel(
                # Path to the solar model file
                args["solar_model"],
                # "spec" referring to OCO-HDF solar model band index
                spec,
                spectral_unit=:Wavelength
            ) for spec in spec_array
        )

    elseif args["solar_model"][end-2:end] == ".nc"
        # Use the TSIS model
        solar_models = Dict(
            spec => RE.TSISSolarModel(
                args["solar_model"],
                spectral_unit=:Wavelength
            ) for spec in spec_array
        )

        for (spec, sm) in solar_models
            # In-place conversion of solar model units
            RE.convert_solar_model_to_photons!(sm)
        end
    end
    @info "... done!"


    #=
        Create the spectral windows!
        (they are created using a helper function will will make sure
        that the spectral grid is congruent with the ABSCO sampling)

        These window limits could be read from a config file as well..
    =#

    spectral_windows = Dict{Int, RE.SpectralWindow}()

    if 1 in spec_array

        spectral_windows[1] = RE.spectralwindow_from_ABSCO(
            "o2",
            0.7592152960425568, 0.7714610963322822, 0.760,
            5.0e-3,
            abscos["O2"],
            Unitful.μm # or u"μm"
        )

    end

    if 2 in spec_array
        spectral_windows[2] = RE.spectralwindow_from_ABSCO(
            "weak_co2",
            1.5979699810546206, 1.617757907862207, 1.60,
            5.0e-3,
            abscos["CO2"],
            Unitful.μm # or u"μm"
        )
    end

    if 3 in spec_array
        spectral_windows[3] = RE.spectralwindow_from_ABSCO(
            "strong_co2",
            2.0476103795182246, 2.0796702096182256, 2.0,
            5.0e-3,
            abscos["CO2"],
            Unitful.μm # or u"μm"
        )
    end

    # Need some static data (NUS grid, CO2 covariance matrix)
    h5_oco_static = h5open(joinpath(EXAMPLE_DATA, "l2_oco_static_input.h5"), "r")

    #=
        Non-uniform sampling (NUS) grid
        (read the NUS knots from the OCO static file)
    =#

    nus_dict = Dict{Int, Vector{Bool}}()
    for spec in spec_array
        @info "Creating non-uniform sampling data for $(spectral_windows[spec])."
        # The NUS knots are in wavenumber
        nus_ww = h5_oco_static["Spectrum_Sampling/nonuniform_grid_$(spec)"][:]
        # .. convert to wavelength
        nus_wl = 1e4 ./ nus_ww
        # find which wavelengths in this spectral window are in common with the
        # NUS knots from the file
        wl_common = intersect(nus_wl, spectral_windows[spec].ww_grid)
        # Where are the common wavelengths found?
        nus_idx = searchsortedfirst.(Ref(spectral_windows[spec].ww_grid), wl_common);

        # Now create a new boolean mask array with the same length as the
        # high-res wavelengths
        nus = zeros(Bool, spectral_windows[spec].N_hires);
        # .. and set it to `true` for every spectral point that is to be calculated!
        nus[nus_idx] .= 1;
        # Store it in the dict.
        nus_dict[spec] = nus;
    end


    # Grab the CO2 covariance matrix from the ACOS static file
    # (and multiply by (ppm^2) to get to ppm units.
    CO2_covar = h5_oco_static["Gas/CO2/covariance"][:,:] .* 1e12

    close(h5_oco_static)

    #=
        Read the aerosol MIE tables once; they are scene-independent. The GaussAerosol
        objects themselves are still created per scene below, because retrieval updates
        are written back into them, and the tropospheric AOD prior is read back out of
        them.
    =#
    if args["aerosols"]
        @info "Reading aerosol MIE tables ..."

        miemom_ice = read_ACOS_aerosol(
            joinpath(EXAMPLE_DATA, "l2_aerosol_combined.h5"),
            "ice_cloud_MODIS6_deltaM_50",
            wavelength=true
        )
        miemom_water = read_ACOS_aerosol(
            joinpath(EXAMPLE_DATA, "l2_aerosol_combined.h5"),
            "wc_008",
            wavelength=true
        )
        miemom_strat = read_ACOS_aerosol(
            joinpath(EXAMPLE_DATA, "l2_aerosol_combined.h5"),
            "strat",
            wavelength=true
        )

        # All five tropospheric types are pre-read; every scene picks its top two
        trop_types = ["DU", "SS", "BC", "OC", "SO"]
        miemom_trop = Dict(name => read_ACOS_aerosol(
            joinpath(EXAMPLE_DATA, "l2_aerosol_combined.h5"),
            name,
            wavelength=true
        ) for name in trop_types)

        @info "... done!"
    end

    # Big sounding ID loop! Each process runs its own chunk; the SharedArray-backed
    # ABSCO tables stay alive as long as any process holds a reference to them.

    for sounding_id in sounding_id_list


	# Skip existing file! (check the output directory, not the cwd)
	if isfile(joinpath(args["output"], "$(sounding_id).h5"))
            @info "[MAIN] File exists. Skipping sounding $(sounding_id)"
            continue
        end

        # Free up memory, maybe useful for multi-processing
        # NOTE This is generally not recommended for fast retrievals, but ACOS retrievals
        # take ~minutes.
        GC.gc()

        @info "##################################"
        @info "[MAIN] RETRIEVING $(sounding_id)"
        @info "##################################"

        # Touch an init file if needed
        if args["touch_init"]
            touch_fname = joinpath(args["output"], "$(sounding_id).h5.init")
            run(`touch $(touch_fname)`)
        end
        #=
            Read in the retrieval inputs for this scene
        =#

        @info "Reading in scene inputs ..."

        scene_inputs = Dict(
            spec => OCO_read_inputs_from_l1b_and_met(
                args["L1b"],
                args["L2Met"],
                band_idx=spec,
                sounding_id=sounding_id,
                l2cpr_fname=args["L2CPr"]
                ) for spec in spec_array
            )

        @info "... done!"

        # Skip bad soundings immediately
        _input = first(values(scene_inputs))
        if _input["sounding_qual_flag"][sounding_id] != 0
            @info "Bad sounding quality for $(sounding_id). Exiting."

            # Remove init file
            if args["touch_init"]
                touch_fname = joinpath(args["output"], "$(sounding_id).h5.init")
                new_touch_fname = joinpath(args["output"], "$(sounding_id).h5.error")
                run(`mv $(touch_fname) $(new_touch_fname)`)
            end

            # Move on to next sounding
            continue
        end

        #=
            Create dispersion objects!
        =#
        my_dispersions = Dict{Int, RE.SimplePolynomialDispersion}()
        for spec in spec_array
            @info "Creating dispersion object for $(spectral_windows[spec])."

            # Get the FP/Frame index
            fp_idx, frame_idx = scene_inputs[spec]["fp_frame_idx"][sounding_id]
            
            # Note that the dispersion polynomial coefficients are present
            # in every instance of `scene_inputs`.

            my_dispersions[spec] = RE.SimplePolynomialDispersion(
                scene_inputs[spec]["dispersion"][fp_idx],
                1:1016,
                spectral_windows[spec]
            );
        end


        #=
            Create the atmospheric elements to be used in the retrieval!
        =#

        # Start with an empty vector
        atm_elements = RE.AbstractAtmosphereElement[]

        # Add all available gases
        for (gas_name, gas) in gases
            push!(atm_elements, gas)
        end

        # Add Rayleigh scattering
        push!(atm_elements, RE.RayleighScattering())

        #=
            Add the aerosols we use for every scene (ice cloud, water cloud, statospheric
            sulphur). This can change from scene to scene, so we must do it for each
            new sounding ID.
        =#

        if args["aerosols"]

            @info "Using aerosols."

            #=
                Ice cloud
            =#
            @info "Adding ice cloud ..."
            aer_ice = RE.GaussAerosol(
                "Ice",
                miemom_ice,
                true, # relative pressure?
                0.0, # height p/psurf
                0.04, # width p/psurf
                Unitful.NoUnits,
                0.755, # ref wavelength
                u"µm", # ref wavelength unit
                exp(-5.382), # Total AOD at reference point
                );

            push!(atm_elements, aer_ice)

            #=
                Water cloud
            =#
            @info "Adding water cloud ..."
            aer_water = RE.GaussAerosol(
                "Water",
                miemom_water,
                true, # relative pressure?
                0.75, # height p/psurf
                0.1, # width p/psurf
                Unitful.NoUnits,
                0.755, # ref wavelength
                u"µm", # ref wavelength unit
                exp(-4.382), # Total AOD at reference point
                );

            push!(atm_elements, aer_water)

            #=
                Stratospheric aerosol
            =#
            @info "Adding stratospheric aerosol ..."
            aer_strat = RE.GaussAerosol(
                "ST",
                miemom_strat,
                true, # relative pressure?
                0.03, # height p/psurf
                0.04, # width p/psurf
                Unitful.NoUnits,
                0.755, # ref wavelength
                u"µm", # ref wavelength unit
                exp(-5.116), # Total AOD at reference point
            );

            push!(atm_elements, aer_strat)

            #=
                Now add the two largest contributors to tropospheric aerosols from MERRA
            =#
            # These are potentially hard-coded, but really look at "/Metadata/CompositeAerosolTypes"
            # (the `trop_types` list itself and their MIE tables were read in before the
            # sounding ID loop)

            # (add 1 to account for 0-based vs 1-based indexing..)
            trop_idx = scene_inputs[first(spec_array)]["met"][sounding_id]["aerosol_sort_met"] .+ 1
            # Find where the indices are 1 or 2 (to get the top two aerosols)
            # (or adjust to your liking, ..)
            trop_choice_idx = indexin([1,2], trop_idx)
            trop_chosen = trop_types[trop_choice_idx]

            @info "Top two aerosols are: $(trop_chosen)"

            for idx in trop_choice_idx
                @info "Selecting aerosol properties for $(trop_types[idx])"

                this_trop_miemom = miemom_trop[trop_types[idx]]

                # Extract height (fraction of psurf), width (fraction of psurf), AOD
                gauss_params = scene_inputs[first(spec_array)]["met"][sounding_id]["aerosol_gauss_params_met"][:, idx]

                # The position of the Gaussian parameters was inferred from the L2FP code..
                # (might need checking). Note we make conversions here to make sure that all
                # inputs to the GaussAerosol have the correct float type.

                this_trop_height = convert(my_type, gauss_params[2])
                this_trop_width = convert(my_type, gauss_params[3])
                # Override -- ACOS says we have to do 0.05 width
                this_trop_width = convert(my_type, 0.05)
                this_trop_aod = convert(my_type, gauss_params[4])

                @info "Creating Gauss-type aerosol for $(trop_types[idx])."
                this_trop_gauss = RE.GaussAerosol(
                    trop_types[idx],
                    this_trop_miemom,
                    true, # relative pressure?
                    this_trop_height, # height p/psurf
                    this_trop_width, # width p/psurf
                    Unitful.NoUnits,
                    convert(my_type, 0.755), # ref wavelength
                    u"µm", # ref wavelength unit
                    this_trop_aod, # Total AOD at reference point
                )
                # Push this aerosol into the list of atmospheric elements

                push!(atm_elements, this_trop_gauss)

            end
        end
        # Finished populating the list of atmospheric elements!
        #@info "Atmospheric elements: $(atm_elements)"

        #@info "Creating state vector ..."
        # Create a state vector with a helper function.
        state_vector = create_statevector(
            spectral_windows,
            my_dispersions,
            atm_elements;
            lambertian=args["Lambertian"],
            retrieve_aerosols=args["retrieve_aerosols"],
            retrieve_psurf=args["retrieve_psurf"]
        )

        N_sv = length(state_vector)

        #=

            Create buffers. Buffers are pre-allocated objects and arrays which the various
            functions then use to in-place modify and place intermediate results into.
            This dramatically reduces the amount of allocations which would negatively
            impact overall performance.

        =#

        @info "Create buffers ..."

        # Will contain outputs of ISRF application. These values seem to work for
        # a normal 3-band OCO-type retrieval.
        inst_buf = RE.InstrumentBuffer(
            zeros(my_type, 5000),
            zeros(my_type, 5000),
            zeros(my_type, 1016),
        )
        # Will contain outputs of radiance, jacobians and
        # dispersion indices. We make this a ScalarRTBuffer because
        # the instrument only measures Intensity, and not the polarization components.

        # We use ScalarRTBuffer because the instrument measures scalar radiance!
        rt_buf = RE.ScalarRTBuffer(
            Dict(spectral_windows[i] => my_dispersions[i] for i in spec_array),
            RE.ScalarRadiance(my_type, 3*1016), # Hold the radiance
            Dict(sve => RE.ScalarRadiance(my_type, 3*1016) for sve in state_vector.state_vector_elements),
            Dict(spectral_windows[i] => zeros(Int, 0) for i in spec_array), # Hold the detector indices
            u"ph/s/m^2/sr/µm", # Radiance units for the forward model, this must be in the same units as the L1B data..
        )


        # Choose radiance type depending on whether user wants polarization or not
        if args["polarized"]
            rad_type = RE.VectorRadiance
        else
            rad_type = RE.ScalarRadiance
        end


        # Choose the surface type depending on user input
        if args["Lambertian"]
            # This is NOT the default, the number represents the polynomial order maximum
            surface_list = [(:Lambertian, 3) for x in spec_array]
        else
            #=
            This is the default as per ACOS specification. The first numer is the polynomial
            order maximum. The other 3 parameters are the RPV kernel parameters:
                1) Hot-spot parameter ρ
                2) Asymmetry parameter Θ
                3) Anisotropy parameter k

            Note that this order is kept from the way how XRTM ingests them.
            =#
            surface_list = [(:RPV, 3, 0.05, -0.1, 0.75) for x in spec_array]
        end


        # Will contain everything needed to run a retrieval
        buf = RE.EarthAtmosphereBuffer(
            state_vector, # The state vector
            [spectral_windows[i] for i in spec_array], # The spectral window (or a list of them)
            surface_list, # Surface type for each band (same order as spectral windows)
            atm_elements, # Atmospheric elements
            Dict(spectral_windows[i] => solar_models[i] for i in spec_array), # The solar model(s),
            [:XRTM for i in spec_array], # RT model
            rad_type, # Radiance type, depending on user choice
            rt_buf, # The pre-allocated RT buffer
            inst_buf, # The pre-allocated instrument buffer
            N_RT_lev, # The number of retrieval or RT pressure levels
            72, # The number of meteorological pressure levels
            my_type # The chosen Float data type (e.g. Float16, Float32, Float64)
        )

        @info "... done!"


        # Setting the RT options

        # Grab the number of high streams from ARGS
        Nhigh = args["Nhigh"]

        # The monochromatic calculations are doing using first-order polarized RT, and then
        # a fast two-stream multiple scattering scalar calculation.
        mo1 = Dict()
        mo2 = Dict()

        mo1["solvers"] = ["single"]
        mo1["add"] = true
        mo1["sun_normalized"] = true
        mo1["spectral_phase_function"] = !(args["constant_phasefunction"])
        mo1["n_coefs"] = 3
        mo1["streams"] = 2
        mo1["options"] = [
            "output_at_levels",
            "calc_derivs",
            "source_solar",
            "psa",
            "sfi",
            "save_leg_polys",
            "save_phase_mats"
            ]

        # Make SS contributions polarized if needed
        if args["polarized"]
            push!(mo1["options"], "vector")
        end

        if args["aerosols"]
            push!(mo1["options"], "delta_m")
            push!(mo1["options"], "n_t_tms")
        end

        mo2["solvers"] = ["two_stream"]
        mo2["add"] = true
        mo2["sun_normalized"] = true
        mo2["spectral_phase_function"] = !(args["constant_phasefunction"])
        mo2["n_coefs"] = 3
        mo2["streams"] = 2
        mo2["options"] = [
            "output_at_levels",
            "calc_derivs",
            "source_solar",
            "psa",
            "sfi",
            "save_leg_polys",
            "save_phase_mats"
            ]

        if args["aerosols"]
            push!(mo2["options"], "delta_m")
            push!(mo2["options"], "n_t_tms")
        end

        for (swin, rt) in buf.rt

            empty!(rt.model_options)
            push!(rt.model_options, mo1)
            push!(rt.model_options, mo2)

        end


        #=
            High-stream options for LSI
        =#

        hmo1 = Dict()
        hmo1["solvers"] = ["single"]
        hmo1["add"] = true
        hmo1["sun_normalized"] = true
        hmo1["spectral_phase_function"] = !(args["constant_phasefunction"])
        hmo1["streams"] = Nhigh
        hmo1["options"] = [
            "output_at_levels",
            "calc_derivs",
            "source_solar",
            "psa",
            "sfi",
            "save_leg_polys",
            "save_phase_mats"
            ]

        # Make SS contributions polarized if needed
        if args["polarized"]
            push!(hmo1["options"], "vector")
        end

        if args["aerosols"]
            push!(hmo1["options"], "delta_m")
            push!(hmo1["options"], "n_t_tms")
        end

        hmo2 = Dict()
        hmo2["solvers"] = ["two_os"]
        hmo2["add"] = true
        hmo2["sun_normalized"] = true
        hmo1["spectral_phase_function"] = !(args["constant_phasefunction"])
        
        hmo2["streams"] = Nhigh
        hmo2["options"] = [
            "output_at_levels",
            "calc_derivs",
            "source_solar",
            "vector",
            "psa",
            "sfi",
        ]

        hmo3 = Dict()
        hmo3["solvers"] = ["eig_bvp"]
        hmo3["add"] = true
        hmo3["sun_normalized"] = true
        hmo1["spectral_phase_function"] = !(args["constant_phasefunction"])
        hmo3["streams"] = Nhigh
        hmo3["options"] = [
            "output_at_levels",
            "calc_derivs",
            "source_solar",
            "psa",
            "sfi",
            ]

        if args["aerosols"]
            push!(hmo3["options"], "delta_m")
            push!(hmo3["options"], "n_t_tms")
        end

        if args["LSI"]

            if args["polarized"]
                # Use SS (vector), 2OS (vector) and EIG_BVP (scalar) for polarized run
                high_options = [hmo1, hmo2, hmo3]
            else
                # Use SS (scalar) and EIG_BVP (scalar) for scalar run
                high_options = [hmo1, hmo3]
            end

        else

            # No LSI, set this to `nothing`
            high_options=nothing

        end

        #=
            Process the scene
        =#

        (solver, fm_kwargs), proc_time = @timed process_snid(
            spectral_windows,
            scene_inputs,
            state_vector,
            sounding_id,
            buf;
            max_iter=args["max_iterations"],
            gamma=args["gamma"],
            dsigma_scale=args["dsigma_scale"],
            co2_cov=CO2_covar,
            high_options=high_options,
            nus_dict=args["NUS"] ? nus_dict : nothing,
        )

        @info "[MAIN] $(sounding_id) finished in $(proc_time) seconds"

        # Return buffer, solver and forward model arguments for single-ID retrieval
        if (args["max_iterations"] == 0) & (length(sounding_id_list) == 1)
            @info "No iterations requested - returning buffer, solver and FM keyword args."
            return buf, solver, fm_kwargs
        end

        this_result = collect_results(solver, buf)

        if !isnothing(this_result)

            # Output file name:
            outfname = joinpath(args["output"], "$(sounding_id).h5")

            results = Dict()
            results[sounding_id] = this_result
            @info "Writing results for $(sounding_id)"
            @debug "Opening $(outfname) for write access."
            fid = h5open(outfname , "w")
            for (k,v) in this_result
                isnothing(v) && continue

                @debug "Writing out $(k)"
                try
                    write(fid, k, v)
                catch
                    @warn "Failed writing $(k)."
                end
            end
            close(fid)

            # Remove init file
            if args["touch_init"]
                touch_fname = joinpath(args["output"], "$(sounding_id).h5.init")
                if isfile(touch_fname)
                    run(`rm $(touch_fname)`)
                else
                    @warn "[MAIN] Init file $(touch_fname) not found! Maybe someone deleted it!"
                end
            end

            @info "Done retrieving $(sounding_id)"

        end

        # Return buffer, solver and forward model arguments for single-ID retrieval
        if (length(sounding_id_list) == 1)
            @info "Returning!"
            return buf, solver, fm_kwargs
        end

    end # End sounding ID loop

end



# Entry point for PackageCompiler.jl (`create_app`)
function julia_main()::Cint

    main(ARGS)
    return 0

end

end # module
