# Pinned products of a prefix and its decimation in one binary rectangle

Let \(S_n(x)=\{\sum_{i<n}e_ix^i:e_i\in\{0,1\}\}\) and \(Y_n(x)=|S_n(x)|\) in \(\mathbb F_p\), where \(x\ne0\). Fix positive integers \(b,l\), and put \(A=S_b(x)\), \(B=S_l(x^b)\), \(a=|A|\), \(c=|B|\), \(N=ac\), and \(u=\min(a,c)\). Set \(D=\ln(2+u/\max(1,N/p))\). With an absolute constant \(C\),
\[
 Y_{bl}(x)\ \ge\ \frac{(a-1)^2(c-1)^2}{N^2/p+CND}
 \ \gg\ \min\{p,N/D\}.                                                   \tag{1}
\]
Only the \(bl\) original binary sites are used, with no order condition. The earlier two-rectangle estimate gives a constant-factor product at width \(2bl\). Here the logarithmic loss is at most \(\ln(2+u)\). If \(N/(pD)\to\infty\), (1) gives \(Y_{bl}(x)=(1-o(1))p\) since then \(u\to\infty\). In particular \(S_{2bl}(x)=\mathbb F_p\) eventually in that regime, by adding two disjoint copies of a set with more than half the field. [Two-rectangle bound](two-rectangles-of-original-bits-separate-a-prefix-and-its-decimation.md)

## Encoding the product on the original sites

Fix two endpoints \(a_0\in A,b_0\in B\), and choose binary words for them. For arbitrary endpoints \(a_1\in A,b_1\in B\), form the product \((a_1-a_0)(b_1-b_0)\) using their actual digit differences. Each coefficient difference on either axis belongs to \(\{0,1\}\) or \(\{0,-1\}\) according to the fixed bit of the chosen endpoint. Thus the coefficient of the cell \(i+bj\) is either zero or a sign fixed in advance by the two chosen words. Adding one on every negative-sign cell produces a binary word; this translates all endpoint products by the same field element. All the cells are distinct physical positions. Consequently \(S_{bl}(x)\) contains a translate of the whole set \((A-a_0)(B-b_0)\) for each pair of pins. Different pins may require different translations. This argument also works for arbitrary two lists of field elements when each physical site carries the product of its row and column entries.

## Counting collisions for a pinned product

Write \(G=A\times B\). For each affine line \(L\) of finite nonzero slope put \(t_L=|L\cap G|\). At each pin use only the \((a-1)(c-1)\) input pairs with both differences nonzero. A collision of the products for \((v,w),(v',w')\) is equivalent to collinearity of the pin and the cross-pairs \((v,w'),(v',w)\). The latter two points may agree, and both differ from the pin in each coordinate. Summed over all pins, the ordered collision count is exactly \(\sum_L t_L(t_L-1)^2\). We show
\[
                 \sum_L t_L(t_L-1)^2\le N^3/p+C N^2D .                 \tag{2}
\]
The sharp-incidence input is the 2026 preprint of Miao and Xie, Theorem 1.2: for \(r\ge\max(2,16N/p)\), the number of lines meeting \(G\) at least \(r\) times is \(O(N^2/r^3+N/r)\). Pinned shifted products and their relation to collinear triples have an earlier treatment for square grids in Murphy, Petridis, Roche-Newton, Rudnev and Shkredov, Theorem 29. [Prime-field rich-line estimate](https://arxiv.org/html/2609.35190v1#S1.T2) · [Earlier pinned product bound](https://arxiv.org/pdf/1702.01003#page=38)

Put \(\mu=N/p\) and \(r_0=\lceil\max(2,16\mu)\rceil\). Along the non-axis lines \(t_L\le u\). The contribution of \(t_L^3\) from \(t_L\ge r_0\) is at most \(C N^2D\): in a dyadic range \([r,2r)\) it is \(O(N^2+Nr^2)\), there are \(O(D)\) ranges, and \(Nu^2\le N^2\). If \(\mu<1\), the remaining terms \(t_L(t_L-1)^2\) cost \(O(N^2)\) because every ordered pair of distinct grid points lies on a unique line and \(r_0\le16\).

For \(\mu\ge1\), use the exact mean \(\mu\) over the \(p\) lines of each slope. Over all slopes including the two axes, \(\sum_L(t_L-\mu)^2=pN-N^2/p\), by counting incident ordered pairs and individual points. Over the \(p-1\) non-axis slopes one therefore has
\[
 \sum_L t_L^3=(p-1)p\mu^3+3\mu\sum_L(t_L-\mu)^2+\sum_L(t_L-\mu)^3.
\]
The constant term is at most \(N^3/p\) and the variance term costs at most \(3N^2\). On \(t_L<r_0\) the centered cube is at most \(17\mu(t_L-\mu)^2\); on larger lines its positive part is bounded by the dyadic estimate. This proves (2) with the stated leading coefficient. At some pin the collision count is at most (2) divided by \(N\). Cauchy–Schwarz bounds the number of distinct nonzero products there from below by (1); the physical encoding completes the proof.

## Several strides at the same width

Let \(m_0=1\), \(m_i=b_1\cdots b_i\) and \(Y_i^*=Y_{b_i}(x^{m_{i-1}})\). Iterating (1) gives, for an absolute \(C_1\ge2\),
\[
 Y_{m_k}(x)\ge
 \frac{\min\{p,\prod_{i=1}^k Y_i^*\}}
      {\prod_{i=2}^k C_1\ln(2+Y_i^*)}.                                   \tag{3}
\]
Indeed at step \(i\) the sides have cardinalities \(Y_{m_{i-1}}(x)\) and \(Y_i^*\). Each exceeds one, so \((a-1)(c-1)\ge N/4\). The denominator loss per step is at most \(C_1\ln(2+Y_i^*)\), and moving accumulated divisors outside the minimum only weakens the bound. In particular, (3) applies at the natural width \(n=\lceil\log_2p\rceil\) to any such product \(m_k\le n\), by padding with zero digits.

There is a counting limit on tests assembled from a bounded number of products of axis words. If \(n=bl\) and both sides grow, a single product of two pinned binary differences has at most \(2^{2(b+l)}\) choices even if the two pins vary and each pinning carries its own prescribed translation. A fixed deterministic cellwise function of \(k\) binary words from each axis has at most \(2^{k(b+l)}\) output tapes. Thus such tests, using just those input choices, need \(k\gg bl/(b+l)\) for a positive exponential rate per original site. For a balanced rectangle this is order \(\sqrt n\). All the remaining binary words of the rectangle are still available; this limit describes the restricted tests and leaves the uniform original-word bound open.
