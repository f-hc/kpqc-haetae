{ pkgs, rustPkg }:
let
  useLld = pkgs.stdenv.hostPlatform.system == "x86_64-linux";
in
pkgs.mkShell (
  {
    packages =
      with pkgs;
      [
        basedpyright
        bash-language-server
        cargo-audit
        cargo-auditable
        cargo-crev
        cargo-cyclonedx
        cargo-deny
        cargo-expand
        cargo-nextest
        cargo-outdated
        cargo-sonar
        marksman
        ruff
        rustPkg
        taplo
        vscode-json-languageserver
      ]
      ++ pkgs.lib.optional useLld llvmPackages.bintools;
  }
  // pkgs.lib.optionalAttrs useLld {
    RUSTFLAGS = "-C link-arg=-fuse-ld=lld";
  }
)
