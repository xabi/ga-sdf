# Use the same upstream nixpkgs revision as the project's development shell.
let
  lock = (builtins.fromJSON (builtins.readFile ../../../devenv.lock)).nodes.nixpkgs-src.locked;
  pkgs = import (builtins.fetchTarball {
    url = "https://github.com/${lock.owner}/${lock.repo}/archive/${lock.rev}.tar.gz";
    sha256 = lock.narHash;
  }) {};
in assert pkgs.calculix-ccx.version == "2.23";
pkgs.calculix-ccx.overrideAttrs (old: {
  pname = "calculix-ccx-elastic-witness";
  patches = old.patches ++ [ ./witness.patch ];
  postInstall = (old.postInstall or "") + ''
    mv "$out/bin/ccx" "$out/bin/ccx-elastic-witness"
  '';
})
