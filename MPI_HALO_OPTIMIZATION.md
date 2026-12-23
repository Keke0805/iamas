# MPI halo optimization

## Stage 1: Measure halo exchange

The measurement-only build preserved field contents, halo depths, and update order. Its 6-minute run used 120 nodes with three MPI ranks per node. Each rank ran two Kokkos OpenMP threads bound to separate MPEs. It completed four model steps and compared 68 double-precision state variables against the pinned Kokkos OpenMP baseline. All 1,005,641,120 values were bitwise identical.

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

## Stage 2: Group the RK input exchanges

The grouped implementation combines the contiguous halo calls for `theta_m`, `scalars`, optional `chem`, `pressure_p`, `phi_p`, and `rtheta_p`. Each uses time level 1. The group is rebuilt at each RK input exchange.

The 6-minute check completed four steps and found zero bit-pattern differences across the same 68 state variables. Average `halo_rk_input` time fell from 5.1499 to 1.8581 seconds per rank, a 63.9% reduction. Average total integration time changed from 158.6598 to 158.3230 seconds.

The matching 30-minute run completed 20 steps with zero model errors. Average `halo_rk_input` time fell from 10.0479 to 4.1146 seconds per rank, a 59.1% reduction. Average integration time changed from 359.4966 to 358.4187 seconds, a 0.30% reduction. For the full halo collection, the baseline direct exchange counter reported 24.7486 seconds per rank. The grouped run's direct counter reported 19.6917 seconds, while the newly grouped RK exchange took 4.1146 seconds. Adding the separately timed group exchange gives 23.8063 seconds, 3.8% below the baseline total. This counter addition accounts for the fact that grouped messages do not pass through the direct-field counter.

The RK input improvement reproduced at both tested durations. The 0.30% whole-integration difference is from one paired comparison across separate jobs. Average root model time was 414.4892 s for individual exchanges and 415.3073 s for the grouped implementation.

## Stage 3: Test reuse of communication lists and buffers

The reuse candidate built the group and allocated its communication buffers once. Each step repacked the current field values, and core finalization released the group and buffers. Verification job `11782523` had zero bit-pattern differences across the 68 four-step output fields.

| 30-minute measurement | Rebuild per step, job `11780567` | Reuse, job `11782801` |
|---|---:|---:|
| Group construction calls per rank | 20 | 1 |
| Average RK input time per rank (s) | 4.1146 | 4.1538 |
| Maximum rank RK input time (s) | 16.4801 | 16.6865 |
| Average integration time per rank (s) | 358.4187 | 358.9683 |

Reuse eliminated 19 constructions per rank. Construction of the group and registration of its fields already took 0.0007 s per rank over all 20 steps. That timer excludes creation of the actual buffers. The experiment also reused those buffers and showed no measured reduction in RK input time, so the grouped implementation from stage 2 remains the baseline.

## Stage 4: Overlap RK initialization with halo exchange

The candidate posts the grouped receives and sends, then copies the owned cells and the edge fields used by RK initialization. It completes local halo copies and MPI communication before copying the remaining cells. The initialization assignments are unchanged and each destination cell is written once. Verification job `11783181` had zero bit-pattern differences across the 68 four-step output fields.

The comparable timer includes the full exchange and RK setup on both sides. Over four steps that average was 2.2212 s per rank for blocking grouped exchange and 2.2251 s for overlap.

| 30-minute measurement | Blocking group, job `11780567` | Overlap, job `11783459` |
|---|---:|---:|
| Average RK input plus setup time per rank (s) | 5.9292 | 5.9509 |
| Average integration time per rank (s) | 358.4187 | 358.8397 |
| Average root model time per rank (s) | 415.3073 | 415.9540 |

The owned-cell setup and edge copies provided 1.4331 s of work per rank between posting and completing the exchange. Finishing the exchange still took 3.6218 s per rank on average. These timers cover local copies, MPI completion, unpacking, and buffer release. They do not measure transport progress during local computation. This implementation showed no improvement in the combined interval, so stage 2 remains the retained implementation.

## Partition and output measurements

The current 360-way partition contains 268,888 cells. Its rank cell counts range from 725 to 769, with a mean of 746.91 and a standard deviation of 7.56. This measures the balance of owned cell counts. Chemistry work per column, cut edges, halo size, and per-step rank arrival times would need their own measurements to evaluate a different partition.

The 30-minute halo timing runs disabled the regular output streams. An earlier production run attributed 1,783.37 s to output. A separate two-step instrumented I/O run spent 332.30 s of cumulative maximum-rank time in PnetCDF write completion, compared with 0.54 s in field packing and gathering. Its output frequency was increased for the measurement. The next comparison for output would keep production output intervals and change the PIO rank arrangement from the current six ranks with stride 60.

Detailed logs and job metadata are stored with the experiment results under `ordinary-transport-mpe-20261125/mpi-halo-20261224` in the shared workspace.
