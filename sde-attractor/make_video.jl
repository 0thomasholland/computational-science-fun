# Join the snapshots of a Fokker–Planck run into density.mp4, using ffmpeg.
# sde_push.jl calls this. To redo it for run 2: julia make_video.jl 2

function make_video(run_dir::AbstractString; fps=10)
    times = [parse(Float64, m[1]) for m in match.(r"^(\d+\.\d+)\.png$", readdir(run_dir)) if m !== nothing]
    isempty(times) && error("No snapshots found in $run_dir")

    list = joinpath(run_dir, "frames.txt")
    write(list, join("file '$t.png'\nduration $(1 / fps)\n" for t in sort(times)))
    video = joinpath(run_dir, "density.mp4")
    run(`ffmpeg -loglevel error -y -f concat -i $list
        -vf "scale=trunc(iw/2)*2:trunc(ih/2)*2" -c:v libx264 -pix_fmt yuv420p $video`)
    rm(list)
    println("Video saved → ", video)
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) && error("Give a run number, for example: julia make_video.jl 2")
    make_video(joinpath(@__DIR__, "fp_runs", "run_" * lpad(ARGS[1], 3, '0')))
end
