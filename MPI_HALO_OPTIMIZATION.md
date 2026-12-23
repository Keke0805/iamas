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

The first candidate merges six contiguous RK input halo calls for `theta_m`, `scalars`, optional `chem`, `pressure_p`, `phi_p`, and `rtheta_p`. Each remains at time level 1. The group is rebuilt at each RK input exchange. Its setup cost was negligible in the measured configuration.

The 6-minute check completed four steps and found zero bit-pattern differences across the same 68 state variables. Average `halo_rk_input` time fell from 5.1499 to 1.8581 seconds per rank, a 63.9% reduction. Average total integration time changed from 158.6598 to 158.3230 seconds.

The matching 30-minute run completed 20 steps with zero model errors. Average `halo_rk_input` time fell from 10.0479 to 4.1146 seconds per rank, a 59.1% reduction. Average integration time changed from 359.4966 to 358.4187 seconds, a 0.30% reduction. For the full halo collection, the baseline direct exchange counter reported 24.7486 seconds per rank. The grouped run's direct counter reported 19.6917 seconds, while the newly grouped RK exchange took 4.1146 seconds. Adding the separately timed group exchange gives 23.8063 seconds, 3.8% below the baseline total. This counter addition accounts for the fact that grouped messages do not pass through the direct-field counter.

The stable timing supports this field group as a retained stage. The measured change is concentrated in the RK input exchange. Its effect on end-to-end integration remains small because that exchange is a small fraction of total integration time.

Detailed logs and job metadata are stored with the experiment results under `ordinary-transport-mpe-20261125/mpi-halo-20261224` in the shared workspace.
