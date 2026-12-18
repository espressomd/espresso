# Automated kernel generation with waLBerla

The scripts in this directory generate the kernels for lattice-based algorithms.

The following dependencies need to be in the Python path:

* pystencils (https://i10git.cs.fau.de/pycodegen/pystencils)
* lbmpy (https://i10git.cs.fau.de/pycodegen/lbmpy/)
* waLBerla's Python components. Here the same version should be used as
  the one used to build ESPResSo. One way is to use the copy fetched in
  ESPResSo's `build/_deps/walberla-src/python/` directory.

The Python dependencies can be pip installed locally with the following command:

```sh
python3 -m venv codegen
source codegen/bin/activate
python3 -m pip install -c "$(git rev-parse --show-toplevel)/requirements.txt" \
    numpy cython sympy islpy jinja2 setuptools packaging
python3 -m pip install \
  git+https://gitos.rrze.fau.de/cs10/pycodegen/lbmpy.git@e9efe343e42858f11c8844795326efa4f00681df \
  git+https://gitos.rrze.fau.de/cs10/contributors/jean-noel-grad/pystencils.git@e851f4e322d0c7771802169e7afac83b7f7da868
deactivate
```

The kernels can be regenerated with this shell script:

```sh
# adapt these paths to the build environment
source codegen/bin/activate
export PYTHONPATH="$(realpath $(git rev-parse --show-toplevel)/build/_deps/walberla-src/extra/legacy_codegen/src/)"

# convenience functions
function generate_lb_kernels {
  python3 $(git rev-parse --show-toplevel)/maintainer/walberla_kernels/generate_lb_kernels.py $@
}
function generate_ek_kernels {
  python3 $(git rev-parse --show-toplevel)/maintainer/walberla_kernels/generate_ek_kernels.py $@
}
function format_kernels {
  $(git rev-parse --show-toplevel)/maintainer/format/clang-format.sh -i *.h
  $(git rev-parse --show-toplevel)/maintainer/format/clang-format.sh -i *.cpp -style "{Language: Cpp, ColumnLimit: 0}"
  $(git rev-parse --show-toplevel)/maintainer/format/clang-format.sh -i *.cu  -style "{Language: Cpp, ColumnLimit: 0}"
  $(git rev-parse --show-toplevel)/maintainer/format/clang-format.sh -i *.cuh -style "{Language: Cpp}"
}

# LB kernels
cd $(git rev-parse --show-toplevel)/src/walberla_bridge/src/lattice_boltzmann/generated_kernels/
generate_lb_kernels --kernels all
generate_lb_kernels --kernels all --single-precision
generate_lb_kernels --kernels all --gpu
generate_lb_kernels --kernels all --gpu --single-precision
format_kernels

# EK kernels
cd $(git rev-parse --show-toplevel)/src/walberla_bridge/src/electrokinetics/generated_kernels/
generate_ek_kernels --kernels all
generate_ek_kernels --kernels all --single-precision
generate_ek_kernels --kernels all --gpu
generate_ek_kernels --kernels all --gpu --single-precision
format_kernels
mv ReactionKernel*.{cpp,h,cu} $(git rev-parse --show-toplevel)/src/walberla_bridge/src/electrokinetics/reactions/generated_kernels/
```

The code generation is not deterministic, therefore the list of changes might
be quite large. If you only adapted a few lines in a specific template file,
then you only need to commit the corresponding output files.

WARNING: The code generation sorts the arguments alphabetically by symbol name.
If you rename something, you may have to adapt the order of arguments in the
calling code!
