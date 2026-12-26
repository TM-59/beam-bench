# beam-bench

Mechanics of materials and structures in C11: beam deflection, buckling, trusses, fatigue and vibration, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook (`docs/theory`) with a figure, the function that implements it and the test that checks it numerically.

## Status

Work in progress. The first model and the theory handbook skeleton come in M1.

## Planned models

Mechanics of materials and structures: Euler–Bernoulli beam deflection, Euler buckling load of columns, Truss analysis by the finite element method, Stress concentration around a hole, Fatigue life with S–N curves and Miner's rule, Natural frequencies of a beam, Torsion of circular shafts, Mohr's circle and principal stresses, Thin-walled pressure vessels.

## License

MIT, see [LICENSE](LICENSE).
