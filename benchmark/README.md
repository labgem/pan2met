# benchmark of `pan2met`

The benchmark of the `pan2met` is done in the branch `benchmark`.
To go to this git branch, type:
```bash
git checkout benchmark
```

## `pan2met` against PathoLogic

## `pan2met` against MinPath

`pan2met` uses MetaCyc reaction identifiers.
[`MinPath`](https://github.com/mgtools/MinPath/) uses to predict MetaCyc pathway via an EC number list input converted internally to MetaCyc reaction identifiers.

To install `MinPath`, we used the following procedure:

```
git clone https://github.com/mgtools/MinPath/
cd MinPath
git checkout 46d3e81
```

We use the git revision `46d3e81`, the latest git revision at time of writing this note (Fri Sep 11 14:46:51 2026).

It is important to note that MinPath uses a fixed release of MetaCyc and KEGG versions.
The version available for this git revision was the version available in 2021.
This will lead to inherent difference in the reference database with the MetaCyc version used during the benchmark: it is expected that the updated MetaCyc pathway includes annotation that were missing in the 2021 freeze. This has to be taken into account for the comparison of prediction results.

### `MinPath` algorithm overview

`MinPath` uses a Mixed Integer Linear Programming approach to identify a minimal set of pathway that covers the given set of reactions.


### Benchmark procedure


## Hardware
with `lscpu` (excerpt)

``` bash
lscpu | grep -E "^Architecture:|^CPU\(s\):|^CPU max MHz:|^Model name:"
```

``` text
Architecture:                            x86_64
CPU(s):                                  14
Model name:                              Intel(R) Core(TM) Ultra 7 265U
CPU max MHz:                             2100.0000
```

## Software environment

Minimal Debian 13 (Trixie) on a QEMU KVM machine with 2 vCPUs and 2048 GB virtual memory.
