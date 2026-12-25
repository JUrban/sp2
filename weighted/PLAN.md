# Weighted radial averaging

The first comparison beyond dimension 96 used the explicit Cohn–Zhao Appendix A formula. A more discriminating finite comparison uses the largest root of the Jacobi polynomial for the Levenshtein endpoint. Direct evaluation shows that some of our compact kernels beyond dimension 240 lose against that stronger baseline. Retain all the cyclic witnesses for comparison and try a different method.

The proposed radial weight is the positive part of log(R/r). Apply the spherical addition formula at every test center, integrate over test centers, and control the off-diagonal integral by the Jacobi equation at the largest zero. With logarithmic inward depths a,b the sign at leading order is governed by the integral of ab exp(−a−b)(D−a−b). Its zero is D=4. The diagonal price divided by the squared mean weight is exactly two times the price for a constant weight, giving the target factor 2/exp(2) at the enlarged radius. This is a relative comparison to one finite code bound. Recent asymptotic work uses other methods and can have a better exponent.

Check all distances, first via upper envelopes with gamma moments and then via an independent numerical integration for diagnostics. Keep strict decimal bounds only where the full rational and interval verification passes.
