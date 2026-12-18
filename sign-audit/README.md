# Independent finite sign check for j = 5, t = 10

Run python3 verify.py in this directory to check both included histograms.
To regenerate with GNU C++, 64-bit GMP limbs and OpenMP on Linux (allow 8 GiB RAM):

    g++ -O3 -march=native -fopenmp hist.cpp -lgmp -o hist
    ./hist 22 > hist22.txt
    ./hist 23 > hist23.txt
    python3 verify.py

Use only the two supported deck sizes. The counts index T minus its minimum D=m(m²−1)/6.
For subset S of size k, count assignments to weights 0,...,k−1 by choosing the label
at weight k−1 and shifting the smaller histogram by (k−1) times that label.
Store offsets relative to the minimum given by pairing ascending labels with descending weights.
Split the deck into weights 0,...,10 and 11,...,m−1. For each 11-label subset,
convolve its histogram with the complementary histogram and shift by 11 times
the sum of complementary labels. Each permutation appears exactly once.
The 12-label histogram for m=23 is generated on demand.

Counts through 11 labels fit in unsigned 32 bits (11!). Each product coefficient
is at most 11! times 12!, below 2^64, so GMP multiplication in base 2^64
performs exact convolution without carries. Final totals fit in signed 128 bits.
Maximum half-histogram length is below 1024 (even the bound 1+22*36 suffices).
The flattened offsets fit in signed int (at most choose(23,11)*793).
The verifier checks symmetry, nonnegativity and total mass, evaluates the divisor
recursions W*a=a log and Lambda*1=log and encloses the normalized sum using
rational interval arithmetic around Python Decimal.ln. Neither window hits an
integer endpoint. This tests two finite signs only, with no claim about later m.
