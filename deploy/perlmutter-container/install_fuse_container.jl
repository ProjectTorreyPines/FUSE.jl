# Install FUSE + all ProjectTorreyPines packages into a container image and
# compile a PackageCompiler system image (sys_fuse.so).
#
# Adapted from deploy/perlmutter/install_fuse_environment.jl, with the Lmod
# module-file generation, IJulia kernelspec creation, and /global/common host
# paths removed. Those concerns are handled outside the container:
#   - the Jupyter kernel is a host-side kernel.json (see install_kernel.sh)
#   - module loading is replaced by `podman-hpc run`
#
# Driven entirely by environment variables set in the Containerfile:
#   FUSE_INSTALL_DIR   install/depot location          (default /opt/fuse)
#   JULIA_CPU_TARGET   sysimage CPU target              (required)
# Optional:
#   FUSE_MAKEFILE      path to FUSE Makefile to parse   (default /opt/build/Makefile)
#   FUSE_BUILD_VERSION FUSE release to install, e.g. v1.2.1 (from the
#                      Containerfile's FUSE_VERSION build arg; empty = newest
#                      registered FUSE)

@assert (Threads.nthreads() == 1) "Error: Installing FUSE sysimage requires running Julia with one thread"
@assert ("JULIA_CPU_TARGET" in keys(ENV)) "Error: Must define JULIA_CPU_TARGET environment variable"

install_dir = get(ENV, "FUSE_INSTALL_DIR", "/opt/fuse")
cpu_target = ENV["JULIA_CPU_TARGET"]
makefile = get(ENV, "FUSE_MAKEFILE", "/opt/build/Makefile")

import Pkg

println("### Setup main environment for installer")
Pkg.activate()
Pkg.Registry.add(Pkg.RegistrySpec(url="https://github.com/ProjectTorreyPines/FuseRegistry.jl.git"))
Pkg.Registry.add("General")
Pkg.add("PackageCompiler")
Pkg.update()  # also flips Pkg's "registry updated this session" flag so the
              # Pkg.add() below will not re-fetch (and revert) the registry edits
using PackageCompiler

println()
println("### Rewrite FuseRegistry SSH (git@github.com:) URLs to anonymous HTTPS")
# The FuseRegistry stores package repos as git@github.com: URLs. Julia's CLI git
# tries to clone those over SSH, which fails in a credential-free container
# (no ssh binary / no keys). Since all ProjectTorreyPines packages are public,
# rewrite the cloned registry's Package.toml repo fields to HTTPS so clones work
# anonymously. This is independent of git config / $HOME, so it always applies.
function rewrite_registry_ssh_to_https()
    n = 0
    for depot in DEPOT_PATH
        regroot = joinpath(depot, "registries")
        isdir(regroot) || continue
        for (root, _, files) in walkdir(regroot)
            for f in files
                f == "Package.toml" || continue
                path = joinpath(root, f)
                s = read(path, String)
                s2 = replace(s, "git@github.com:" => "https://github.com/")
                if s2 != s
                    chmod(path, 0o644)
                    write(path, s2)
                    n += 1
                end
            end
        end
    end
    return n
end
println("    rewrote ", rewrite_registry_ssh_to_https(), " Package.toml file(s)")

println()
println("### parse PTP packages from Makefile: ", makefile)
function get_packages_from_makefile(makefile)
    for line in eachline(makefile)
        if occursin(r"^FUSE_PACKAGES_MAKEFILE\s*:=", line)
            pkg_line = replace(line, r"^FUSE_PACKAGES_MAKEFILE\s*:=" => "")
            return split(strip(pkg_line))
        end
    end
    error("Could not find FUSE_PACKAGES_MAKEFILE in $makefile")
end
packages = get_packages_from_makefile(makefile)
pkgs_using = join(packages, ", ")
println("    ", packages)

println()
println("### Setup FUSE environment in ", install_dir)
Pkg.activate(install_dir)
# Revise is listed explicitly: FuseExamples notebooks open with `using Revise`
# (fluxmatcher.ipynb cell 0), and the container serves those through its Jupyter
# kernel. It is NOT a FUSE dependency. The v1.1.6 image got it from a dedicated
# late Containerfile layer that was built into that release but never merged to
# master, so v1.2.0 — built from master — shipped without it.
# FUSE is pinned to the image's release (FUSE_BUILD_VERSION): unpinned, Pkg.add
# installs the newest registered FUSE, so rebuilding an older release would
# silently bake a newer FUSE under the older tag.
fuse_build_version = get(ENV, "FUSE_BUILD_VERSION", "")
fuse_pin = tryparse(VersionNumber, fuse_build_version)
if fuse_pin === nothing && !isempty(fuse_build_version)
    @warn "FUSE_BUILD_VERSION=$fuse_build_version is not a version number; installing the newest registered FUSE"
end
println("    FUSE version: ", fuse_pin === nothing ? "newest registered" : fuse_pin)
pkg_specs = map([["FUSE", "Plots", "IJulia", "WebIO", "Interact", "EFIT", "ArgParse", "Revise"]; packages]) do name
    if name == "FUSE" && fuse_pin !== nothing
        return Pkg.PackageSpec(; name, version=fuse_pin)
    end
    return Pkg.PackageSpec(; name)
end
Pkg.add(pkg_specs)
Pkg.build("IJulia")

println()
println("### Eagerly install lazy artifacts (e.g. MKL) so the image runs offline")
# Pkg.add/instantiate skip artifacts marked `lazy = true`; those normally
# download on first @artifact_str access at runtime (observed: MKL). Walk every
# (Julia)Artifacts.toml in the depot and download all artifacts for this
# platform, including lazy ones, so they are baked into the image.
import Pkg.Artifacts: select_downloadable_artifacts, ensure_artifact_installed
function install_all_artifacts(depot)
    installed = 0
    pkgsdir = joinpath(depot, "packages")
    isdir(pkgsdir) || return installed
    for (root, _, files) in walkdir(pkgsdir)
        for f in files
            (f == "Artifacts.toml" || f == "JuliaArtifacts.toml") || continue
            toml = joinpath(root, f)
            local arts
            try
                arts = select_downloadable_artifacts(toml; include_lazy=true)
            catch err
                @warn "Could not parse $toml" exception = err
                continue
            end
            for (name, meta) in arts
                try
                    ensure_artifact_installed(name, meta, toml)
                    installed += 1
                catch err
                    @warn "Failed to install artifact $name from $toml" exception = err
                end
            end
        end
    end
    return installed
end
println("    installed/verified ", install_all_artifacts(first(DEPOT_PATH)), " downloadable artifact(s)")

println()
println("### Materialize TurbulentTransport Git LFS model files")
# TurbulentTransport ships its NN weights via Git LFS; a Pkg install leaves
# ~130-byte pointer stubs that the package downloads into its own package dir
# on first use — impossible later in a read-only image (SIF). Materialize
# every model now so the image is complete and works offline/read-only.
import TurbulentTransport
if isdefined(TurbulentTransport, :ensure_model_file!) && isdefined(TurbulentTransport, :is_lfs_pointer)
    let root = joinpath(pkgdir(TurbulentTransport), "models"), n = 0
        for (dir, _, files) in walkdir(root), f in files
            path = joinpath(dir, f)
            if TurbulentTransport.is_lfs_pointer(path)
                TurbulentTransport.ensure_model_file!(path)
                n += 1
            end
        end
        println("    materialized $n model file(s)")
    end
else
    @warn "TurbulentTransport LFS helpers not found — models may remain pointer stubs in the image"
end

println()
println("### Create precompile script")
# FUSE_PRECOMPILE_WORKLOAD=light traces only the tutorial (one full
# ActorWholeFacility pipeline) instead of tutorial + test suite — a smaller
# sysimage emission for memory-constrained builders (e.g. 16 GB CI runners),
# at the cost of precompile coverage for the per-case/actor variants.
# FUSE_PRECOMPILE_WORKLOAD=none skips the sysimage entirely (pkgimages only) —
# required on aarch64, where no FUSE sysimage variant can link (see below).
precompile_execution_file = joinpath(install_dir, "precompile_script.jl")
workload = get(ENV, "FUSE_PRECOMPILE_WORKLOAD", "full")
println("    workload: $workload")
precompile_cmds = if workload == "light"
    """
    using FUSE, EFIT, $pkgs_using
    include(joinpath(pkgdir(FUSE), "docs", "src", "tutorial.jl"))
    """
else
    """
    using FUSE, EFIT, $pkgs_using
    include(joinpath(pkgdir(FUSE), "docs", "src", "tutorial.jl"))
    include(joinpath(pkgdir(FUSE), "test", "runtests.jl"))
    """
end
write(precompile_execution_file, precompile_cmds)

if workload == "none"
    # aarch64: the FUSE sysimage data blob (~3.2 GB) exceeds the ±2 GiB span
    # of the R_AARCH64_PREL32 relocations Julia emits, so sys_fuse.so cannot
    # link there regardless of CPU target or workload (x86_64 escapes via the
    # medium code model's .ldata large-data section, which aarch64 lacks).
    # Ship the image with per-package pkgimages only; the fuse launcher falls
    # back to plain julia when sys_fuse.so is absent.
    println()
    println("### Skipping sysimage build (FUSE_PRECOMPILE_WORKLOAD=none) — pkgimages only")
else
    println()
    println("### Precompile FUSE sys image")
    sysimage_path = joinpath(install_dir, "sys_fuse.so")
    create_sysimage(["FUSE"]; sysimage_path, precompile_execution_file, cpu_target)
    chmod(sysimage_path, 0o555)
end

println()
println("### Record IJulia kernel.jl path for host-side kernelspec")
# The host kernel.json (see install_kernel.sh) needs the in-container path to
# IJulia's kernel.jl. Resolve and persist it next to the sysimage.
import IJulia
kernel_jl = joinpath(pkgdir(IJulia), "src", "kernel.jl")
@assert isfile(kernel_jl) "Could not locate IJulia kernel.jl at $kernel_jl"
write(joinpath(install_dir, "ijulia_kernel_path.txt"), kernel_jl)
println("    ", kernel_jl)

println()
println("### FUSE container install complete")
