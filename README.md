# Parallelized tensor network simulator with belief propagation

This repository provides a parallelized simulator for estimating expectation values of quantum circuits using belief propagation on tensor networks, built on top of the Tensor Computing API (TCAPI).

The library targets tensor-product-state representations—primarily MPS and PEPS—and provides utilities to construct circuit-induced factor graphs, run BP (loopy BP where appropriate), and aggregate observables efficiently across distributed computing resources.

**Key points**
- Focus: expectation-value evaluation of quantum circuits via tensor network simulation with belief propagation
- Built as an application-layer library on top of the Tensor Computing API (TCAPI)
- Tensor network formats: tensor product states such as MPS and PEPS
- Parallelism: thread-level and MPI-style process-level parallel execution
- Use cases: benchmark typical circuits/problems for paper-ready test calculations

> Note: This repository is intended as a foundation for test codes and benchmarking; the API may evolve as features are added.

## Tensor Computing API (TCAPI)

TNBP uses the [public Tensor Computing API (TCAPI) specification](https://tensorcomputingapi.github.io/)
for its tensor operations. TCAPI was previously named Tensor Computing Interface (TCI).

The TCAPI paper cites this repository as Ref. [76]:

Sun, R.-Y., Shirakawa, T., Kohshiro, H., Sheng, D. N., Yunoki, S.  
*Tensor computing application programming interface: An application-oriented, lightweight API for portable high-performance tensor network computations*

[APS Open Science **1**, 000214 (2026)](https://doi.org/10.1103/dmx5-95ny).
Published 13 November 2026; selected as an **Editors' Suggestion**.

The preprint is also available on [arXiv:2512.23917](https://arxiv.org/abs/2512.23917).

### Current TCAPI integration

TNBP headers and sample programs use `tcapi/tcapi.h` and namespace `tcapi`.
The bundled CPU adapter is in `external/min-tci/include/tcapi`; its directory
name is retained. See [adapter documentation](external/min-tci/README.md) for
supported operations, binary I/O, diagnostics and limitations. The legacy
`external/min-tci/include/tci` is retained only for adapter compatibility checks;
TNBP does not maintain a second legacy implementation.

SVD/eigh outputs are diagonal matrices. Tensor copies use `tcapi::copy`,
and linear combinations take `std::cref` inputs. `TensorProductState` construction
from tensors takes `ctx` as the first argument; deep copying is explicit
with `state.copy(ctx)`, while ordinary copying is disabled and moves are allowed.

The validated backends are gqten on CPU and tcapi-cuda for the estimator
applications, imaginary-time evolution, MCMC sampler and selected test suites. See
[CUDA setup](apps/README.cuda.md), the [sampler guide](apps/mcmc_sampling/README.md)
and [test coverage](test/README.md). Cytnx configurations are not validated.
CPU and CUDA tensor checkpoint formats differ; use the backend that wrote the files.

### CUDA backend

`external/tcapi-cuda` pins the standard CUDA default-pool implementation.
CUDA memory-pool support is required; there is no direct-allocation fallback.
Tensor storage is independently owned and may outlive its creating Context.
Ordinary operations require an initialized Context on the same GPU.

Use one backend include root per build and rebuild after changing it.
`TCAPI_CUDA_ROOT` can select an external checkout; alternative CUDA
implementations are not bundled or included in the regular validation scope.
See [CUDA setup](apps/README.cuda.md) and the
[ownership contract](external/tcapi-cuda/docs/pool-foundation.md).

## Graph tensor conventions

See [graph, tensor-axis and ownership conventions](docs/graph_tensor_conventions.md)
for endpoint normalization, edge ordering, rank-local tensor storage, ownership during contraction and
bond shifts, and partial tensor inputs.
See [portable TPS checkpoints](docs/portable_checkpoints.md) for estimator-to-sampler
state sharing with a different MPI process count.
See also [automatic MCMC grouping](docs/automatic_mcmc_grouping.md) for the
original-graph selection policy and shared manual/automatic execution plan.

BP uses the [positive-real-trace convention](docs/bp_trace_phase.md) for
message updates, convergence checks and checkpoint migration.

## Requirements

### Backend repository access

As of October 2026, neither **tensor-ng-dev (gqten)** nor **tcapi-cuda** is
publicly available. Access permission to the selected backend repository is
required to clone its submodule and build with it. Listing these submodules in
TNBP does not grant access to their contents. Without permission, submodule
initialization will fail; a recursive clone attempts all restricted backends.

Initialize only the backend you intend to use, after obtaining access:

```sh
# CPU: gqten, used by the bundled adapter in external/min-tci
git submodule update --init --recursive external/tensor-ng-dev
# GPU: standard CUDA default-pool backend
git submodule update --init --recursive external/tcapi-cuda
```

For CPU installation, see [tensor-ng-dev](https://github.com/gracequantum/tensor-ng-dev).
For CUDA and cuTENSOR requirements and application build instructions, see
[CUDA setup](apps/README.cuda.md). A CUDA build does not require the gqten
submodule; a CPU build does not require the tcapi-cuda submodule.

## Sample Programs

- [Estimator](apps/estimator/README.md): apply a QASM circuit and evaluate local
  Pauli expectation values, using CPU or CUDA tensors.
- [Estimator with checkpoints](apps/estimator_restart/README.md): select
  measurement layers, repeat a circuit and save/load rank-local states.
- [Imaginary-time evolution](apps/imaginary_time_evolution/README.md): evolve a
  Pauli-string Hamiltonian with second-order Trotter operators, BP compression,
  local energy summaries and portable restart. Small-system CPU and CUDA
  validation covers evolution, compression, measurement and restart; see
  [the validation scope](test/pauli_evolution/README.md#cuda-validation).
- [Kicked Ising lattice example](apps/kicked_ising_lattice/README.md): simulate
  kicked Ising Floquet dynamics on a lattice.
- [Markov-chain Monte Carlo sampler](apps/mcmc_sampling/README.md): sample
  tensor-network states using general-graph boundary MPS, with Metropolis or
  heat-bath updates, manual or automatic grouping, and CPU or CUDA tensors.

For GPU setup and launch instructions for the two estimator applications, see
[the CUDA guide](apps/README.cuda.md). For the sampler's CPU/CUDA build and
launch instructions, see [its README](apps/mcmc_sampling/README.md#build).
Function-specific regression suites and build instructions, including graph
contraction, boundary MPS and sampling, are listed in [the test guide](test/README.md).

## Citation

If you use this code in your research, please cite the TCAPI paper below.
Software citation metadata for TNBP is provided in [CITATION.cff](CITATION.cff).

```bibtex
@article{Sun2026TCAPI,
  title        = {Tensor computing application programming interface: An application-oriented, lightweight {API} for portable high-performance tensor network computations},
  author       = {Rong-Yang Sun and Tomonori Shirakawa and Hidehiko Kohshiro and D. N. Sheng and Seiji Yunoki},
  journal      = {APS Open Science},
  volume       = {1},
  pages        = {000214},
  year         = {2026},
  doi          = {10.1103/dmx5-95ny},
  url          = {https://doi.org/10.1103/dmx5-95ny}
}
```
