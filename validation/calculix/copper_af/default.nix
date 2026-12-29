let witness = import ../umat/default.nix;
in witness.overrideAttrs (old: {
  pname = "calculix-ccx-copper-af";
  patches = old.patches ++ [ ./dispatch.patch ];
  postPatch = old.postPatch + ''
    cp ${./update.f90} copper_update.f90
    echo 'ccx_2.23.a: copper_update.o' >> Makefile
    printf 'copper_update.o: copper_update.f90\n\t$(FC) -O2 -fPIC -frecursive -c $< -o $@\n' >> Makefile
  '';
  postInstall = ''
    mv "$out/bin/ccx" "$out/bin/ccx-copper-af"
    mkdir -p "$out/lib"
    gfortran -shared copper_update.o -o "$out/lib/libcopper-af.so"
  '';
})
