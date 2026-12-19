# Full ideals of binary changes modulo growing powers of two

The [parity convolution estimate (10)](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#many-rows) can be applied several times without conditioning on a successful binary replacement. This gives an ideal covered **in full**, including its higher digits, at a modulus growing with the original width. During the construction the vector space of elements killed by two can change at every step.

## Statement at one finite multiplier

Take $n=2^j$ and use the [minimizing pair and notation](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#the-result-at-the-minimizing-multiplier). Thus $b$ is the fair binary entropy per site in nats at length $N=2n$, the lift has minimal polynomial $P$ of degree $d$, and the starting words are independent and fair on $[-N-d,-d)$ and $[2d,2d+N)$. Put

~~~math
      m=2^r,\qquad 1\le r\le \lfloor\log_2 j\rfloor,\qquad
      L=\lceil j^{41/20}\rceil,\qquad
      G=(\mathbb Z/m\mathbb Z)[T]/(P).
~~~

Suppose along a sequence that

~~~math
                              r^3Lmb\to0.                              \tag{1}
~~~

There is an ideal $H\subseteq G$ determined before the starting words with

~~~math
                       \boxed{\log_2[G:H]\ll r^3 Lm b d.}             \tag{2}
~~~

With probability at least $1-\exp(-c j^{2009/2000})$, for **every** $h\in H$ there is a polynomial $z$ over the integers of degree at most $2d-2$ and height at most $r L (m-1)$ representing $h$, such that **both** starting readings can be increased by $z(x)$ by replacing their binary words. The equality of displacements lifts to the unit. Each request uses one replacement on each side, starting afresh from the same originals.

For example $m$ may be the largest power of two at most $j^{9/10}$ if $b=O((\ln j/j)^3)$. Indeed then $r^3 Lmb=O((\ln j)^6/j^{1/20})$. This rate for $b$ is necessary under failure of growth with a finite normalized Abel limsup in the [short fiber test](an-abel-test-counting-runs-of-missing-short-fibers.md#the-gap-in-possible-abel-growth).

The log index in (2) is $o(d)$ even though $\log_2|G|=rd$. In particular if $P$ is irreducible modulo two then $H=G$ eventually. Indeed if $G/H$ is nonzero, it has a nonzero quotient by twice itself since it is killed by $2^r$. That quotient is a nonzero quotient of the field $G/2G$ and has at least $2^d$ elements.

## The starting rows

Use $r$ groups of $L$ rows, with $m-1$ pairs of colors per row. As in the [common quotient construction](a-common-exceptional-quotient-for-binary-changes.md#the-independent-row-laws), color the chunks

~~~math
                 [2di,2di+d),\qquad
                     2\le |i|\le\lfloor N/(2d)\rfloor-1,
~~~

first independently uniformly among the $2r L(m-1)$ colors. Here $N/d\to\infty$ by $d\ln2\le Nb$ and (1). Use the paired auxiliary binary words in each pair of colors and the sum of their feasible word sets in each row. The uniform law on the resulting digit set is a random law on $G$, since the sum of $m-1$ bits lies in $[0,m)$ at each coordinate. A difference of two support points is realized by paired binary replacements, using only the chunks in the given row. It has an integer representative of degree below $d$ and height at most $m-1$.

Use deficits in **bits** in the rest of the proof. The [thinning calculation](prescribing-chosen-residues-with-disjoint-binary-replacements.md#independent-rows-with-room-for-translations) bounds the expected binary deficit of each paired color family by $O(r L m d b)$, since each side has $\gg N/d$ chunks within $N$ positions. No labels are required. By the [binary sumset estimate](../2026-12-18/quadratic-entropy-loss-for-integer-sums-and-short-shifts-at-every-small-modulus.md#sums-of-different-binary-families), as in (5)–(6) of the common quotient construction, we can fix a deterministic coloring giving mean row deficit at most $C r^2 L m d b$ averaged over all rows. Denote the mean row deficit in group $s$ by $D_s$, including expectation over row data. Then

~~~math
                     \sum_{s=1}^r D_s\ll r^3 L m d b.                 \tag{3}
~~~

The rows are now independent. As before, independently shifting each row by a uniform power of $T$ with exponent in $[0,d)$ preserves disjointness of the exterior masks and multiplies its support differences by that same power. We prepare the deterministic quotients using the unshifted laws first.

## Building the ideals

Start with $H_0=0$, $Q_0=G$. Given $H_{s-1}$, put $Q=Q_{s-1}=G/H_{s-1}$ and

~~~math
                       V=Q[2]=\{x\in Q:2x=0\}.
~~~

This is a binary vector space invariant under multiplication by $T$. Its dimension is at most $d$, since $|Q[2]|=|Q/2Q|$ and $Q$ has at most $d$ additive generators.

For each row in group $s$, project its law to $Q$, then condition on the coset modulo $V$ drawn according to that law. Subtract a representative to obtain a random law on $V$. The mean group deficit is at most $D_s$. Indeed the deficit of a law on any finite abelian group splits as the deficit on a quotient plus the mean deficit inside the fibers, and both terms are nonnegative. All differences still lift to actual row differences since the translations cancel.

Take $\gamma=98/149$ in the [many-row estimate](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#many-rows), so $\gamma<\log_2(1+\log_2(3/2))$ and $\beta=49/100$. Fix $\theta$ equal to its positive projection threshold $\lambda_0$. Apply the [shift averaging lemma (4)](a-common-exceptional-quotient-for-binary-changes.md#averaging-all-conditional-deficits) to a uniform random row of this group with the row index, law and coset revealed. The lemma applies because on the dual of $V$ the shift $S$ is invertible and $\bar P(S)=0$. Indeed $T$ is a unit in $Q$, and $P(T)=0$ descends from $G$. The proof of that lemma uses only these two shift properties, since for every subspace $W$ the sum of $W,SW,\ldots,S^{d-1}W$ is invariant by the monic recurrence. No cyclicity of $V$ as a module is needed.

We obtain a deterministic invariant subspace $K_s$ of $V$ of codimension at most $2D_s/\theta$. After independent shifts and conditioning once more on the cosets modulo $K_s$, the translated laws on $K_s$ have mean projection deficit on every quotient bounded by $\theta$ times its dimension, by the [conditional calculation (7)](a-common-exceptional-quotient-for-binary-changes.md#the-independent-row-laws). The laws are independent since all row choices and conditioning samples are independent, and $K_s$ was fixed using only distributions. The subspace $K_s$ is an ideal of $Q$ by shift invariance. Define $H_s$ as its preimage in $G$ and $Q_s=G/H_s$.

By (10) of the parity estimate, with failure probability at most $C d\exp(-cL^{49/100})$, group $s$ realizes every element of $K_s$ in $Q$ by adding one shifted difference per row. Indeed the convolution has support larger than half the space when its deficit is below one bit, so its support differences give the entire space. This argument includes the zero-dimensional case by using zero changes.

## Combining the requests and bounding the index

Take $H=H_r$. The union bound over the groups is at most $\exp(-c'j^{2009/2000})$ for large $j$, since $\ln d=O(j)$ and $L^{49/100}\ge j^{2009/2000}$. Given any request in $H$, realize its class modulo $H_{r-1}$ using group $r$, then realize the remaining discrepancy in $H_{r-1}$ modulo $H_{r-2}$ with group $r-1$, and continue down to $H_0=0$. All groups are disjoint. The representatives have the asserted degree and height by addition. Forgetting the auxiliary choices preserves the probability lower bound. As in the [lift at the end of the parity proof](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#returning-to-the-two-outside-words), the log absolute norm for a nonzero difference is at most

~~~math
       d\ln((2N+3d)(1+rL(m-1)))+(2N+3d)\ln M(P)
                          =O(n\ln n)<\ln p .
~~~

Finally, multiplication by two gives a surjection $Q_s\to 2Q_{s-1}$ with kernel $Q_{s-1}[2]/K_s$. Its restriction to $2^tQ_s$ surjects onto $2^{t+1}Q_{s-1}$ with no larger kernel. Hence

~~~math
         \log_2|2^tQ_s|
              \le \log_2|2^{t+1}Q_{s-1}|+2D_s/\theta .
~~~

Iterate from $s=r,t=0$ and use $2^rG=0$ and (3) to prove (2). The conclusion gives all ideal residues but leaves open the possible integer corrections by multiples of $m$ and the uniform exponential growth bound.
