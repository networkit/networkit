#!/bin/bash

python3 -m venv pyenv && . pyenv/bin/activate
pip3 install --upgrade pip
pip3 install coveralls cython gcovr==8.3 matplotlib requests setuptools tabulate numpy networkx ipycytoscape seaborn plotly anywidget

mkdir core_build && cd "$_"
export CPU_COUNT=$(python3 $GITHUB_WORKSPACE/.github/workflows/scripts/get_core_count.py)
cmake -DNETWORKIT_BUILD_TESTS=ON -DCMAKE_BUILD_TYPE=Debug -DNETWORKIT_COVERAGE=ON ..
make -j$CPU_COUNT

cd ..
./core_build/networkit_tests -t
./core_build/networkit_tests -r

export CMAKE_LIBRARY_PATH=${CMAKE_LIBRARY_PATH:+$CMAKE_LIBRARY_PATH:}$(pwd)/core_build
export LD_LIBRARY_PATH=${LD_LIBRARY_PATH:+$LD_LIBRARY_PATH:}$(pwd)/core_build

# Link the Python module against the instrumented core, so the Python tests add to the C++ coverage.
# Its build type must match the core's: some classes have extra members without NDEBUG.
export NETWORKIT_BUILD_TYPE=Debug
NETWORKIT_PARALLEL_JOBS=$CPU_COUNT python3 setup.py build_ext --inplace --networkit-external-core
NETWORKIT_PARALLEL_JOBS=$CPU_COUNT pip3 install -e .