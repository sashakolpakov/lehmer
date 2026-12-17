# The two-block entropy increment from several expanding conjugates

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$. Let $`h_m`$ be the Shannon entropy in nats of the sum of the first $`m`$ powers of $`\alpha`$ with independent fair binary coefficients. Suppose there are $`r`$ distinct conjugates $`z_i`$, a positive integer $`s`$, and positive constants $`u,v,\eta`$ such that

~~~math
     e^{u/s}\le |z_i|\le e^{v/s},\qquad |z_i-z_j|\ge\eta/s\quad(i\ne j).
~~~

There are $`c,C>0`$ depending only on $`u,v,\eta`$ such that for every $`m\ge\max(d,Cs)`$,

~~~math
                  h_{2m}-h_m \ge \tfrac{d}{2}\ln 2 + c\,r m/s .
~~~

The separated conjugates contribute to the entropy gained **after subtracting the full parity contribution** at each doubling. Earlier block coding under these hypotheses already gives exponentially many distinct endpoints and an exponential bound on the largest probability of an exact endpoint. The proof below bounds the probability of a whole cube in the conjugate readings, then uses this estimate in the conditional mutual information of the two readings. [Separated-conjugate block coding and the packet estimates (3b)](../2026-12-12/ordinary-binary-block-codes-from-many-small-expanding-conjugates.md#the-bound-survives-arbitrary-deletion-of-positions) · [Shared parity and the one-conjugate increment](the-entropy-surplus-when-two-ordinary-binary-blocks-are-added.md)

## The cost of reading the second block to finite precision

In integral power-basis coordinates let $`U,V`$ be independent width-$`m`$ endpoints. Write $`P=U+\alpha^m V`$, $`M=U-\alpha^m V`$ and $`R`$ for their common residue modulo $`2\mathbb Z[\alpha]`$. The first $`d`$ binary positions make $`U`$ uniform modulo two, so $`R`$ is uniform and independent of $`V`$. Bit complementation shows $`P,M`$ have the same entropy. Together they recover $`U,V`$. Thus

~~~math
           2(h_{2m}-h_m)=d\ln 2 + I(P;M\mid R).
~~~

Write $`D=\mathop{\rm diag}(z_1,\ldots,z_r)`$, and let $`\sigma`$ send an endpoint to the vector of its readings at these conjugates. Center both input vectors. In the observed coordinates the two outputs, after centering and multiplication by $`D^{-m}`$, are $`A+W`$ and $`A-W`$, where $`A=D^{-m}(\sigma(U)-\mathbb E\sigma(U))`$ and $`W=\sigma(V)-\mathbb E\sigma(V)`$. By independence of the binary coefficients,

~~~math
            \mathbb E\|A\|^2 \le \tfrac14\sum_{i=1}^r (|z_i|^2-1)^{-1}
                          \le C_1rs .
~~~

Let $`Q`$ divide each real and imaginary coordinate by $`\sqrt{s}`$ and take its floor. The integer vectors $`Q(A+W)-Q(W)`$ and $`Q(A+W)+Q(A-W)`$ have second moments of their Euclidean norms bounded by $`C_2r`$. This follows by cancelling $`W`$ and bounding the squared rounding error by a constant per coordinate. Each has entropy at most $`C_3r`$ by comparison to the mass proportional to $`e^{-\|k\|^2}`$ on $`\mathbb Z^{2r}`$. Since $`W`$ is independent of $`R`$, the first bound gives $`H(Q(A+W)\mid R)\ge H(Q(W))-C_3r`$. The second gives $`H(Q(A+W)\mid R,Q(A-W))\le C_3r`$. Data processing yields

~~~math
                    I(P;M\mid R) \ge H(Q(W))-2C_3r .
~~~

## Bounding the mass of an entire quantization cell

Write $`B=\sqrt{rs}`$. For one packet of $`s`$ consecutive bits starting at position zero write $`X`$ for its centered vector of conjugate readings. There are constants $`K,\varepsilon,c_0>0`$ as follows. A packet is good when $`\|X\|\le KB`$. If $`b`$ is its bad probability and $`q`$ is the supremal probability of a ball of radius $`\varepsilon B`$ under its conditional good law, then

~~~math
                      b+(1-b)q \le e^{-c_0r}.
~~~

This is the earlier packet estimate (3b) with a full packet. Its hypotheses hold for complex-separated points as above. The disk mean-value inequality and Parseval give operator norm squared at most $`C s`$ and squared Frobenius norm in $`[rs,Crs]`$ for the matrix $`(z_i^j)_{i,j}`$ with $`0\le j<s`$. Hanson–Wright applied to two independent packet draws bounds the probability of their difference lying in a sufficiently small ball about zero by $`2e^{-c r}`$. The same inequality controls the bad probability. Bounded $`r`$ uses the second and fourth moments of the difference and Paley–Zygmund as in (3b). [Packet proof](../2026-12-12/ordinary-binary-block-codes-from-many-small-expanding-conjugates.md#the-bound-survives-arbitrary-deletion-of-positions) · [Hanson–Wright inequality, Theorem 1.1](https://arxiv.org/abs/1306.2872)

Keep complete packets that start at $`Ls,2Ls,\ldots`$ where the integer $`L`$ is large enough that

~~~math
                  K/(e^{Lu}-1) + \sqrt{2}\,e^{-Lu} < \varepsilon .
~~~

Fix the bits outside these packets, all packet flags, and all the bad packets. The good packets remain independent. Fix a target cell of $`Q`$ and read the good packets backwards. At a good packet starting at $`j`$, divide the residual target by $`D^j`$. Contributions from earlier good packets after this division have norm at most $`KB/(e^{Lu}-1)`$. The target cell itself has diameter at most $`\sqrt{2}B e^{-Lu}`$ after division, since $`j\ge Ls`$. Thus the present packet must land in a particular ball of radius $`\varepsilon B`$. Each possible admissible value gives another translated target for the earlier packets. Induction bounds the probability of the cell by $`q`$ to the number of good packets. Averaging the independent flags and using the packet estimate gives a bound of $`e^{-c_0r k}`$ where $`k\ge m/(Ls)-2`$ is the number of retained packets. This is uniform in the original target cell.

Min-entropy bounds Shannon entropy from below, giving $`H(Q(W))\ge c_4rm/s-C_4r`$. Substituting into the conditional information inequality and taking $`m\ge Cs`$ proves the displayed increment. For $`n=2^j m_0`$ with $`m_0\ge\max(d,Cs)`$ its iteration yields

~~~math
     h_n \ge h_{m_0}+\tfrac d2\ln(n/m_0) + c(r/s)(n-m_0).
~~~

A fixed lower bound on $`r/s`$ therefore gives a uniform exponential support rate in the degrees and widths satisfying the hypotheses. For an arbitrary sequence of units there is no such lower bound established here.
