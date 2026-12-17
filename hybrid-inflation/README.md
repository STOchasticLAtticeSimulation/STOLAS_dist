# hybrid-inflation

The hybrid-inflation code that used to live in this directory has moved to its own repository:

**https://github.com/STOchasticLAtticeSimulation/hybrid-inflation**

Please use that repository for the hybrid-inflation sample and its scripts.
The hybrid model of the main code is still available here: build *STOLAS/* with `make MODEL=3`
(see the top-level [README](../README.md)).

## Note on versions

The code and data in the hybrid-inflation repository are those used in

> T. Murata and Y. Tada, "STOchastic LAttice Simulation of hybrid inflation",
> [arXiv:2603.04850](https://arxiv.org/abs/2603.04850).

The hybrid inflation model (`MODEL=3`) in the main code (*STOLAS/*) is under continued
development, so its specification (parameters, output files, file naming, etc.) may differ
from that of the paper's code, and the two are not guaranteed to share the same interface
or to give identical results.
