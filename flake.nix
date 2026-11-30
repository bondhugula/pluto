{
  description = "Pluto - an automatic parallelization tool based on the polyhedral model.";

  inputs = {
    # Pluto's dependencies (isl, cloog, pet, ...) are git submodules built
    # in-tree, so the flake's own source must include them.
    self.submodules = true;
    nixpkgs.url = "github:nixos/nixpkgs/nixos-unstable";
    nixpkgs-llvm.url = "github:NixOS/nixpkgs/nixos-25.05";
    flake-utils.url = "github:numtide/flake-utils";
  };

  outputs =
    {
      self,
      nixpkgs,
      nixpkgs-llvm,
      flake-utils,
      ...
    }:
    flake-utils.lib.eachDefaultSystem (
      system:
      let
        pkgs = nixpkgs.legacyPackages.${system};
        pkgs-llvm = nixpkgs-llvm.legacyPackages.${system};
        llvm = pkgs-llvm.llvmPackages_15;

        # pet looks for compiler headers in
        # `llvm-config --prefix`/lib/clang/<version>/include, which doesn't exist
        # in nixpkgs' split LLVM outputs. Build such a prefix, and an
        # llvm-config that reports it.
        petClangPrefix = pkgs.runCommand "pet-clang-prefix" { } ''
          dir=$out/lib/clang/${llvm.libclang.version}/include
          mkdir -p $dir
          cp -rs ${llvm.clang}/resource-root/include/. $dir/
          chmod -R u+w $dir
          cp -s ${llvm.openmp.dev}/include/*.h $dir/
        '';
        petLlvmConfig = pkgs.writeShellScript "llvm-config" ''
          if [ "$*" = --prefix ]; then
            echo ${petClangPrefix}
          else
            exec ${llvm.libllvm.dev}/bin/llvm-config "$@"
          fi
        '';

        # libc headers for libclang (see C_INCLUDE_PATH in the dev shell).
        libcInclude = pkgs.lib.optionalString pkgs.stdenv.hostPlatform.isLinux "${pkgs.stdenv.cc.libc.dev}/include";

        # Disable autoconf's detection of LaTeX tools (see the dev shell).
        noPdfDocs = {
          ac_cv_prog_TEXI2DVI = ""; # cloog-isl
          ac_cv_prog_TEXI2PDF = ""; # clan, openscop, piplib
          ac_cv_prog_PDFLATEX = ""; # isl
        };

        pluto = pkgs.stdenv.mkDerivation (
          noPdfDocs
          // {
            pname = "pluto";
            version = "0.13.1-${self.shortRev or self.dirtyShortRev or "unknown"}";

            src = self;

            nativeBuildInputs = with pkgs; [
              autoconf
              automake
              libtool
              pkgconf
              bison
              flex
              perl
              texinfo # candl's configure requires makeinfo
              which
              makeWrapper
              llvm.libllvm # FileCheck, required by configure
            ];

            buildInputs = [
              pkgs.gmp
              llvm.libllvm
              llvm.libclang
            ];

            LLVM_CONFIG = "${petLlvmConfig}";

            postPatch = ''
              patchShebangs .
            '';

            # Regenerates the autotools files of pluto and every submodule.
            preConfigure = ''
              ./autogen.sh
            '';

            enableParallelBuilding = true;

            postInstall = ''
              install -Dm755 inscop $out/bin/inscop
              # polycc points at the build tree; point it at the installed tools.
              substituteInPlace $out/bin/polycc \
                --replace-fail "$PWD/tool/pluto" "$out/bin/pluto" \
                --replace-fail "$PWD/inscop" "$out/bin/inscop"
              # libtool leaves the in-tree library dirs in pluto's RPATH.
              patchelf --shrink-rpath --allowed-rpath-prefixes "$NIX_STORE" $out/bin/pluto
              # pet calls libclang directly, which can't find libc headers on
              # its own.
              wrapProgram $out/bin/pluto \
                --suffix C_INCLUDE_PATH : "${libcInclude}"
            '';

            meta = {
              description = "Automatic parallelizer and locality optimizer based on the polyhedral model";
              homepage = "https://github.com/bondhugula/pluto";
              license = pkgs.lib.licenses.mit;
              mainProgram = "polycc";
              platforms = pkgs.lib.platforms.unix;
            };
          }
        );
      in
      {
        packages = {
          inherit pluto;
          default = pluto;
        };

        devShells.default = pkgs.mkShell {
          packages = with pkgs; [
            git
            gcc

            llvm.clang-tools
            llvm.libllvm
            llvm.lld
            llvm.libclang
            llvm.libcxx
            llvm.openmp

            gdb
            valgrind

            pkgconf
            cmake
            autoconf
            automake
            libtool
            bison
            flex

            gmp

          ];

          # pet parses C with libclang directly, bypassing the Nix compiler
          # wrapper, so it can't find any system headers by itself.
          # Compiler builtin and OpenMP headers: found through LLVM_CONFIG.
          LLVM_CONFIG = "${petLlvmConfig}";
          # libc headers: libclang can only be given these through the
          # environment. gcc reads this too, so list nothing but libc here.
          C_INCLUDE_PATH = pkgs.lib.optionalString pkgs.stdenv.hostPlatform.isLinux "${pkgs.stdenv.cc.libc.dev}/include";

          # The shell has no LaTeX distribution, but the host's texi2dvi may
          # still be on PATH, in which case CLooG tries to build its PDF manual
          # and fails. Preset autoconf's cache so the submodules' configure
          # scripts treat these tools as missing and skip PDF generation.
          ac_cv_prog_TEXI2DVI = ""; # cloog-isl
          ac_cv_prog_TEXI2PDF = ""; # clan, openscop, piplib
          ac_cv_prog_PDFLATEX = ""; # isl
        };
      }
    );
}
