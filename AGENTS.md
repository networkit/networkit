# Instructions for AI Coding Agents

[CONTRIBUTING.md](CONTRIBUTING.md) holds the project policies and the [developer guide](docs/DevGuide.rst) the
rules for code, input handling and tests. Read both before you change code. This file adds only what an agent
needs on top of them.

## Build and Test

    cmake --preset release                  # C++ library and tests in build/release, warnings are errors
    cmake --build --preset release
    build/release/networkit_tests --tests   # all C++ unit tests
    build/release/networkit_tests --gtest_filter=CentralityGTest.testBetweennessCentrality

    python3 setup.py build_ext && pip3 install -e .
    python3 -m unittest discover -v networkit/test/

    ./check_code.sh                         # the style checks of the CI, -w fixes what it can

- `--tests` replaces a `--gtest_filter`. Without an option the binary also runs the benchmarks and the
  debugging cases.
- `check_code.sh` needs clang-format 22. `NETWORKIT_OVERRIDE_CLANG_FORMAT` selects the executable.

## Pull Requests

- Before you open or update a pull request, check the change against each rule in the sections "Style guide",
  "Input and results" and "Unit Tests and Testing" of the developer guide, and run the unit tests and
  `check_code.sh`.
- Say in the description of the pull request that an AI agent wrote it, and name the agent.
