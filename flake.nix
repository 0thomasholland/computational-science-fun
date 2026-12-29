{
  description = "Development environment for computational-science-fun";

  inputs.nixpkgs.url = "github:NixOS/nixpkgs/nixpkgs-unstable";

  outputs =
    { nixpkgs, ... }:
    let
      systems = [
        "aarch64-darwin"
        "x86_64-darwin"
        "x86_64-linux"
        "aarch64-linux"
      ];
      forEachSystem = f: nixpkgs.lib.genAttrs systems (system: f nixpkgs.legacyPackages.${system});
    in
    {
      # One shell for every project here: uv for the Python ones, Julia 1.13 (the
      # version in sde-attractor's Manifest.toml), Rust for seismic-wave-modeller,
      # gfortran and make for critical_cell, and ffmpeg for the animations.
      devShells = forEachSystem (pkgs: {
        default = pkgs.mkShell {
          packages = with pkgs; [
            git
            uv
            julia_113-bin
            cargo
            rustc
            rustfmt
            clippy
            gfortran
            gnumake
            ffmpeg
            git-lfs
          ];
        };
      });
    };
}
