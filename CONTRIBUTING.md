#  Contribution Guidelines and Policies

## Contribution Guidelines

We encourage contributions to the NetworKit source code.
If you encounter any questions regarding NetworKit development open an issue on GitHub or contact the [mailing list][list].

This document gives the guidelines and policies in short form. The [developer guide](docs/DevGuide.rst) holds the
detailed rules: for pull requests in "Contribution Workflow", for code in "Style guide", for input handling in
"Input and results" and for tests in "Unit Tests and Testing". Each rule has an identifier, such as `S12` or `T6`,
that a review can cite. These rules apply to every pull request.

### General Guidelines

- NetworKit comes with a large collection of unit tests.
  Please provide tests for new code and for behavior that is modified.
  See below for instructions on building and running the tests.
- We generally welcome Jupyter notebooks that demonstrate how new algorithms are used. If you add a new feature,
  consider adding a notebook to the `notebooks/` directory (or add your feature to an existing notebook).

### Coding Style

- We use 4 space indentation.
- Adapt to the existing naming conventions. NetworKit generally uses lowerCamelCase
  for (global and local) variables and UpperCamelCase for classes.
- We have a `.clang-format` file in the root directory for C++ code styling. To use it, call `clang-format -style=file <code-file>`. Note: We do not require all code to follow the coding style specified. However, it should be taken as a strong suggestion. If you use clang-format, add an extra line with `// networkit-format` before the includes.     
- `./check_code.sh` runs the style checks of the CI, and `./check_code.sh -w` fixes what it can. It needs
  clang-format 22. The environment variable `NETWORKIT_OVERRIDE_CLANG_FORMAT` selects the executable.

###  Usage of Git

We prefer a linear Git history. In particular:
- Properly rebase your commits on the development branch before posting or updating a PR.
- Do not merge from development branches into feature branches/PRs for no good reason.
- Force push to the feature branches of your fork to update PRs.

###  Building and Running Unit tests

NetworKit comes with a large suite of unit tests. We use the Google Test framework to define and run our tests.
The unit tests can only be run from a clone or copy of the repository and not from a pip installation. In order to run the unit tests, you need to compile them first.

The CMake preset `release` builds the library and the tests in `build/release`, with warnings as errors:

    cmake --preset release
    cmake --build --preset release

Without a preset, set the CMake flag `NETWORKIT_BUILD_TESTS` to `ON`:

    cmake -DNETWORKIT_BUILD_TESTS=ON ..

All unit tests can be executed with:

    build/release/networkit_tests --tests

Single tests can be executed with:

    build/release/networkit_tests --gtest_filter=CentralityGTest.testBetweennessCentrality

`--tests` replaces a `--gtest_filter`. Without an option, the executable also runs the benchmarks and the
debugging cases.

Additionally, one can specify the level of the logs outputs by adding `--loglevel=<log_level>`;
supported log levels are: `TRACE`, `DEBUG`, `INFO`, `WARN`, `ERROR`, and `FATAL`. For more details, see the
output of `build/release/networkit_tests -h`.

The Python tests need the Python module, built from the same clone:

    python3 setup.py build_ext && pip3 install -e .
    python3 -m unittest discover -v networkit/test/

## Policies and Maintainance

### Supported Compilers

We aim to support all releases of GCC and Clang for 5 years. In effect, this means that we can only use C++ features
that have been available in a released GCC or Clang compiler for more than 5 years.

### Deprecation and Removal of APIs

Features need to be deprecated for two releases before they are removed.

*Breaking API changes* should be kept to a minimum. If breaking API changes are done, they should be
clearly documented in CHANGES.md (including guidelines on migrating existing code).
Breaking ABI changes are allowed on every major release. NetworKit does not guarantee a stable ABI
across major releases
(i.e., after upgrading the NetworKit library, you need to recompile programs linking against the library).
Minor and patch releases guarantee ABI stability.

### PR Reviews and Merging

- PRs require at least one review (by a maintainer who is not also the author) before they can be merged.
- PRs should be kept open for at least 7 days *after the last substantial change*.
  This allows others to take a look at the latest version of the PR before it is merged.
  Critical bugfixes are exempt from this policy.

[list]: https://sympa.cms.hu-berlin.de/sympa/subscribe/networkit
