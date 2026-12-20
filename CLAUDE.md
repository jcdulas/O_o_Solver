# CLAUDE.md: working on O_o_Solver

O_o_Solver is a linear finite element solver in C++20, compiled to WebAssembly, that takes its models from the
O_o_Model module (table packages) and gives its results as plain arrays. Start with [README.md](README.md) and the
`README.md` of each module in `src/<module>/`.

## Rules

1. **Legal** ([LEGAL.md](LEGAL.md)): no vendor or product name in code, comments, messages or documents
   ("NASTRAN-95" only to cite NASA's open-source release as a source); never copy or
   quote a vendor's documentation, never add it, an example deck or a result file of a vendor to the repository; no
   vendor file format (no F06-style listing, no binary result format). NASTRAN-95 code is never translated line by line.
   Scientific publications and NASA reports may be cited as the source of a method, with the name the publication
   gives it (author, report number, year). One exception to the names: a comparison document
   (`docs/structural-benchmark-comparison.md`, `docs/thin-plate-solid-bending.md`) may name a commercial solver and
   link to its published verification page as the source of a published value; it gives numbers and their source,
   never a quotation, and nothing of the vendor enters the repository.
2. **English** for everything in the repository. The owner writes in French: answer in French in the conversation.
3. **Readable by an intermediate developer** (about five years of experience): plain C++, small functions, named
   constants, comments that say why and give each formula with its source.
4. **Layering**: `base` → `linalg` → `input` → `elements` → `assembly` → `reduction` → `aero` → `output` → `solutions`
   → `design` → `api`; a module uses only those before it. `wasm/src/Bindings.cpp` only converts between JavaScript and
   `oos::api`. Operating-system headers only in `src/base/platform`, SIMD intrinsics only in `src/linalg/kernels/` (the
   floating-point control register read and written by `src/base/platform/SubnormalModeScope.cpp` is not a kernel).
5. **Coupling by data**: no O_o_Model header nor library; its tables arrive as table packages
   ([docs/table-package.md](docs/table-package.md)) and are read by the data contract (`src/input/contract/`).
6. **WebAssembly threading**: the default build is single-threaded; `OOS_WASM_THREADS` enables shared-memory workers.
   All numerical threading goes through `base::ThreadPool`. JS callbacks stay on the module's calling thread.
7. **C++20 within what GCC 12 has**, `-Wall -Wextra -Wpedantic -Werror` natively. Names: types `CamelCase`, functions
   and variables `camelCase`, members `m_name`, constants `UPPER_CASE`; `.clang-format` (4 spaces, 120 columns).
8. **ShellQuad4 follows [docs/shell-quad4-formulation.md](docs/shell-quad4-formulation.md), ShellTria3
   [docs/shell-tria3-formulation.md](docs/shell-tria3-formulation.md)** (the ShellQuad4 brought to three nodes) **and
   ShellQuad8 and ShellTria6 [docs/shell-quad8-tria6-formulation.md](docs/shell-quad8-tria6-formulation.md)** (the
   same conventions on the quadratic elements); ShellQuad4Drilling, ShellTria3Drilling and the other elements keep
   their own formulation.

## Build and test

```bash
cmake --preset release && cmake --build build/release -j          # native (MSYS2 UCRT64 on the PATH on Windows)
emcmake cmake -S . -B build/wasm -G Ninja -DCMAKE_BUILD_TYPE=Release -DOOS_BUILD_WASM=ON -DOOS_WARNINGS_AS_ERRORS=OFF
cmake --build build/wasm -j
node --test wasm/test/*.test.mjs                               # needs ../O_o_Model/build/wasm/dist
```

The figures of the benchmark pages are replayed by `docs/benchmarks/replay-*.mjs` on every build
([docs/testing.md](docs/testing.md#replays-of-the-benchmarks)), and those of the validation suite that the
documentation quotes by their test: a change that moves one updates the results file (`--write`) or the test and the
page in the same commit.

## Way of working

- Commits on the owner's request only.
- Commit messages must be short, factual and neutral. Describe the project change without references to software
  vendors, products, AI tools or model names, comparisons, or claims about legal compliance.
- Do not append automatic tool-attribution or co-author trailers.
- Line endings LF (`.gitattributes`).
