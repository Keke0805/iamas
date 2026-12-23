# MPI halo optimization

## Stage 1: Measure halo exchange

The measurement-only build preserved field contents, halo depths, and update order. Its 6-minute run used 360 MPI ranks on 120 nodes, with three ranks and two MPE-bound Kokkos OpenMP threads per node/rank arrangement. It completed four model steps and compared 68 double-precision state variables against the pinned Kokkos OpenMP baseline. All 1,005,641,120 values were bitwise identical.

| Direct field exchange phase | 6-minute average rank time (s) | 30-minute average rank time (s) | 30-minute maximum rank time (s) |
|---|---:|---:|---:|
| Total | 8.282651 | 24.748628 | 36.331191 |
| Build communication lists | 0.007578 | 0.037909 | 0.047178 |
| Allocate receive buffers and post receives | 0.007662 | 0.037920 | 0.051097 |
| Pack and post sends | 0.765006 | 3.825896 | 4.605262 |
| Local halo copies | 0.000746 | 0.003591 | 0.004154 |
| Wait for receives and unpack | 7.487585 | 20.773224 | 32.520478 |
| Wait for sends | 0.003251 | 0.016261 | 0.049551 |
| Destroy communication lists | 0.010823 | 0.053828 | 0.069258 |

The 30-minute run completed 20 steps. Direct exchanges took 24.748628 seconds per rank on average, about 6.9% of its 359.4966-second average integration time. The wait-and-unpack interval accounted for 83.9% of direct exchange time. This interval combines MPI receive waiting with unpacking, so its measurement alone cannot assign the whole cost to network latency.

The run made 950,400 direct field calls, posted 5,674,680 send messages, and sent 366,499,369,600 bytes of aggregate payload. These are sums over MPI ranks and count each message at its sender.

The first candidate merges six contiguous RK input halo calls for `theta_m`, `scalars`, optional `chem`, `pressure_p`, `phi_p`, and `rtheta_p`. Each remains at time level 1. A 6-minute check completed four steps and found zero bit-pattern differences across the same 68 state variables. Its average `halo_rk_input` time fell from 5.1499 to 1.8581 seconds per rank. Average total integration time changed from 158.6598 to 158.3230 seconds. A matching 30-minute run is in progress before accepting this as a performance improvement.

Detailed logs and job metadata are stored with the experiment results under `ordinary-transport-mpe-20261125/mpi-halo-20261224` in the shared workspace.
