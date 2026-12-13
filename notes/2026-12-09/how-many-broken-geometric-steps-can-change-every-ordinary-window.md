# A finite-field test for using simultaneous stride growth to recover ordinary growth

Let $n=\lfloor\log_2p\rfloor$, let $m=m(n)\to\infty$ with $m^3=o(n)$, and prescribe $J\ge m$ with $\ln J=o(n)$. At **every sufficiently large prime** there are nonzero coefficients $u_i\in\mathbb F_p$, $i\ge0$, and a single $\lambda$ of order $>p^{1/3}$ with all the following properties.

1. In every $n$ consecutive positions, $u_{i+1}=\lambda u_i$ has at most $O(m)$ exceptions. All consecutive ratios, including the exceptional ratios, have order $>p^{1/3}$. A longer period $P=O(n\sqrt m)$ has $u_{i+P}=c u_i$ **exactly** for another scalar $c$ of order $>p^{1/3}$.
2. In every $n$ consecutive positions, the number of subset sums has logarithm $\Theta(n\ln(m)/m)$. All data and arithmetic are in the original prime field.
3. At **each** stride $m\le j\le J$, from **every** starting position $a\ge0$, the fair binary collision entropy on $u_a,u_{a+j},\ldots,u_{a+(n-1)j}$ is at least
   $$
    n\ln2-O\big(n/\sqrt m+\ln(nJ)\big).
   $$
   In particular each of these lists has $2^{n-o(n)}$ distinct sums. The true lists $\lambda^a,\lambda^{a+j},\ldots,\lambda^{a+(n-1)j}$ have $2^{n-o(n)}$ sums and collision entropy $(1-o(1))n\ln2$ simultaneously for **all** $1\le j\le J$, including stride one.

Consequently, even $O((\ln n)^4)$ exceptions to a single one-step multiplicative law per ordinary window allow slow ordinary growth and simultaneous almost full growth at every stride from $\lceil(\ln n)^4\rceil$ to $J$. This example tests proofs which use the stride marginals and an approximate one-step law. The [original conjectural bound](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md) requires an exact one-step law.

In fact any prescribed restart budget tending to infinity permits this distinction: choose $m\to\infty$ sufficiently slowly below that budget and the first tested stride. A bounded budget preserves the qualitative exponent for **every** $\lambda$. If there are $q$ geometric segments, a longest one has length $h\ge n/q$ and uses a scalar multiple of the genuine $h$-prefix at $\lambda$. Consecutive genuine blocks of this length cover the ordinary $\lambda$-window, so its support is at most the $q$-th power of the support on that segment. Conversely the full modified support has size at most $|S_n(\lambda)|^q$ by its decomposition into $q$ geometric segments. Thus fixed $q$ preserves positivity of the normalized logarithmic support, while no unbounded restart allowance has that property uniformly even under all the specified stride tests.

## Construction

Take $T=\lfloor\sqrt m\rfloor$ distinct primes $h_0,\ldots,h_{T-1}$ between $H=n/(10m)$ and $2H$. The prime number theorem permits this for large $n$, since $m^3=o(n)$. Repeat them in a periodic list $h_k=h_{k\bmod T}$. Divide the nonnegative indices into consecutive blocks of lengths $m h_k$ starting at $a_k$. Choose $B,\lambda,z$ in $\mathbb F_p^\times$. For $0\le t<m$ and $0\le s<h_k$, set
$$
                    u_{a_k+t h_k+s}=z^k(B+t)\lambda^s.                   \tag{1}
$$
The period $P=\sum_{k<T} m h_k$ gives scalar $c=z^T$. The only possible failures of the one-step formula occur at ends of a length-$h_k$ segment. Each $h_k\ge H$ and hence there are at most $n/H+2$ such ends per window.

Within a full block, at a fixed index $s$, the choices of the $m$ binary coefficients give $vB+w$ with $v$ the number chosen and $w$ the sum of their indices $t$. Given $v$, the possible $w$ form the complete integer interval from $v(v-1)/2$ through $v(2m-v-1)/2$. This follows by increasing entries of an increasing $v$-tuple from the right. The resulting formal coefficient alphabet has size
$$
                  D_m=\sum_{v=0}^m (v(m-v)+1)
                      =(m+1)(m^2-m+6)/6.                                \tag{2}
$$
An ordinary window meets at most 12 blocks; each contributes at most $D_m^{2H}$. It also contains a full block of height at least $H$. In that block the $D_m^{h_k}$ polynomials in $B,\lambda$, obtained by assigning one of the $D_m$ coefficients to each of its $h_k$ powers of $\lambda$, are distinct as formal polynomials over $\mathbb F_p$ for large $p$. For independent uniform $B,\lambda\in\mathbb F_p^\times$, a fixed nonzero difference vanishes with probability $O(H/p)$ by the polynomial zero bound. There are at most $T D_m^{4H}$ pairs to check, giving total probability $p^{-1+o(1)}$. Hence all full blocks have the stated distinct sums simultaneously, which proves both bounds in item 2. Partial-block support always satisfies the upper bound since its words may be zero-padded.

## A common good choice at every stride

For $j\ge2mH$ an arithmetic progression of step $j$ has at most one position in any block. For $m\le j<2mH$, call a block bad when $h_k\mid j$. In a good block, positions with the same $s$ must differ by at least $j h_k\ge m h_k$. Thus in either range, after removing the bad blocks in the second range, all sampled sites are distinct in their ordered pair $(k,s)$.

In the second range at most two of the $T$ prime types are bad for large $n$: $j<n$ and $H^3>n$. The $n$-sample progression meets at most $2+nj/(mH)$ consecutive blocks, so it meets at most $O(1+nj/(mHT))$ bad ones. Each contains at most $1+2mH/j$ sampled sites. Their total is $O(n/T+mH/j+1+nj/(mHT))=O(n/\sqrt m)$, using $j\ge m$, $2mH=n/5$, and $j<2mH$. The same estimate holds with zero removals in the first range.

Fix a starting position modulo $P$ and a stride. Use the resulting set of $N\ge n-O(n/\sqrt m)$ retained sites. A nonzero difference of fair words there gives a nonzero polynomial in $B,\lambda,z$ after removing the common initial power of $z$. In fact the monomial $B\lambda^s z^{k-k_0}$ at any occupied site is unique. Its total degree is at most $O(nJ)$ uniformly, because the span in the original sequence is at most $nJ$ and $h_k<n$. Averaging over independent uniform $B,\lambda,z\in\mathbb F_p^\times$, the excess collision probability above $2^{-N}$ is therefore $O(nJ/p)$. The sum of these nonnegative excesses for every tested starting position and stride has expectation $O(PnJ^2/p)$. The true $\lambda$ progressions have corresponding excess $O(nj/p)$ per stride by the ordinary univariate polynomial root bound, with starting position immaterial. Markov's inequality puts both total excesses below $O(PnJ^2/p)$ with probability at least $3/4$ on increasing the absolute constant. This gives item 3 because $P$ is polynomial in $n$, $2^n\le p$, and adding independent discarded bits cannot increase collision probability. Translation by $P$ simply rescales every coefficient, so the conclusions cover all starting positions.

Finally an independent uniform scalar has order $\le p^{1/3}$ only with probability $O(p^{-1/3})$, by the elementary union bound on roots of unity of orders up to $p^{1/3}$. Exclude this event for $\lambda$ and $z^T$ (cost $O(Tp^{-1/3})$ for the latter), and exclude $B+t=0$ for all $t$. Inside the exceptional boundaries but within a block the ratio is $\lambda^{1-h_k}(B+t+1)/(B+t)$. Conditional on $\lambda$, the fraction in $B$ is an injective fractional linear map wherever defined, so the order test costs $O(p^{-1/3})$ for each $k\bmod T,t$. At transitions between full blocks the ratio is $z\lambda^{1-h_k}B/(B+m-1)$ and the same estimate follows by varying $z$. All discarded probability is $o(1)$, compatible with the earlier polynomial tests. This completes the construction.

## A matching lower bound for arbitrary restarts of a typical multiplier

Outside $O(n^2\sqrt p)$ choices of $\lambda\in\mathbb F_p^\times$, the following bound holds **for every choice** of the reset locations and nonzero starting values. Suppose $u_0,\ldots,u_{n-1}$ consists of at most $q$ segments with common ratio $\lambda$. Uniformly for $q\to\infty$, $q\le n$,
$$
      -\ln\Pr\left(\sum_i u_i W_i=\sum_i u_i W'_i\right)
            \ \ge\ \frac{n}{2q}\big(\ln(\pi q)-o(1)\big).                 \tag{3}
$$
Here $W,W'$ are independent fair words. Since support dominates the inverse collision probability, (3) and the construction give matching order $n\ln q/q$ under an $O(q)$ reset budget and the simultaneous large-stride tests. For fair collision entropy the leading constant $1/2$ in (3) is also sharp for arbitrary resets without the stride tests.

For the proof, put $b_Q=4^{-Q}\binom{2Q}{Q}$. For given $q$ take
$$
 B_0=\left\lfloor\frac{n}{2\log_2(4q+1)}\right\rfloor,\qquad
 Q=q+\left\lceil 4\log_2(4q+1)+1\right\rceil .
$$
For large $q$, $Q\le2q$ and $B_0\ge n/(4\log_2(4q+1))$. There are at most $(2Q+1)^{B_0}\le2^{n/2}$ signed polynomials of length $B_0$ and coefficient modulus at most $Q$. Each nonzero polynomial has fewer than $n$ roots in $\mathbb F_p$. Removing those roots for all $q$ between a sufficiently large absolute constant and $n$ costs at most $n^2\sqrt p$ multipliers. For every remaining $\lambda$, zero is the only return with these coefficient and width bounds.

Chop each original segment after every $B_0$ sites. This adds at most $n/B_0$ segments, so after padding with empty segments there are exactly $Q$ lengths $h_i\le B_0$ with sum $n$, and arbitrary nonzero scalars $a_i$ at their starts. Put
$$
           f_h(t)=\prod_{s<h}\cos^2(\pi t\lambda^s/p).
$$
This expression is well-defined on field elements via integer representatives inside each squared cosine. Inverting the Fourier transform and applying Hölder to the segment factors gives
$$
       c = \mathbb E_{t\in\mathbb F_p}\prod_{i=1}^Q f_{h_i}(a_i t)
          \le \prod_{i=1}^Q(\mathbb E_t f_{h_i}(t)^Q)^{1/Q}
          = b_Q^{n/Q}.                                                    \tag{4}
$$
The moment is the collision probability for adding $Q$ independent fair $\lambda$-words of length $h_i$. The zero-return test forces the difference coefficient to vanish separately at every site. A single site has probability $b_Q$ since the two binomial counts must agree. Stirling's formula and $Q-q=O(\ln q)$ give (3), since $(\ln q)^2/q=o(1)$.

When $q\mid n$, take $q$ identical consecutive segments each of length $n/q$ and each starting at one. For large $q$ their length is at most $B_0$. The Fourier expression is exactly $\mathbb E_t f_{n/q}(t)^q=b_q^{n/q}$, attaining the asymptotic coefficient in (3). For unbalanced lengths as close as possible, with $n=qh+r$, one similarly gets $b_q^h b_r$; this gives the same leading constant whenever $q=o(n/\ln n)$. The construction's good choice of $\lambda$ can also be taken outside the exceptional set in (3), which has relative density $o(1)$.

For a true geometric list with ratio $y$, grouping its positions by residues modulo $j$ gives a direct use of (4) at $\lambda=y^j$ with $Q=j$. The general inequality before the equality in (4) applies to **every** $y$ even if the zero-return test fails. In particular if $y^j$ has no nonzero coefficient-$j$ return through width $\lceil n/j\rceil$, then
$$
             -\ln c_n(y)\ \ge\ \frac n j
                       \ln\!\left(\frac{4^j}{\binom{2j}{j}}\right).
$$
This comparison tests the distribution of sums of $j$ independent words on a shorter powered list. At the growing tested stride it gains a factor of order $\ln j$ over transferring binary injectivity from a single residue class. Showing a fixed original growth rate for all eligible multipliers on density-one primes remains open.

For an exact arithmetic check, take $p=2^{31}-1$, $m=3$, heights $5,7,11$, and $(B,z,\lambda)=(113,9293,23981)$. At width ten, enumeration at all 69 starting residues and all strides from three to twenty gives all 1024 distinct sums in each of the 1,242 lists. The retained $(k,s)$ pairs are distinct in every list. The smallest order among the 69 consecutive ratios is 102,261,126. A separate enumeration with $m=2$ verifies the exact count $D_m^{h}$ over full blocks at $h=5,7$. These finite checks concern the construction; the asymptotic comparison uses growing $m$.

## A limit of linear digit rounding when the eigenvalue phases vary

The [rounding argument at real expanding conjugates](when-the-first-power-readings-attain-the-triangular-growth-rate.md) represents a cyclic vector $v$ by $\sum_{k\ge1}a_k M^k v$ with $\sum|a_k|<2$. For general real matrices with nonreal eigenvalue pairs, even $-\ln|\det M|\to0$ does not bound the cost of such a representation. This concerns the linear criterion itself; the interior question for the attractor requires a separate argument.

Take $r\to\infty$ and $0<H=H_r\le1$ with $\ln(1/H)=o(r)$. Let $M$ have $r$ planar blocks $\rho R_{\theta_i}$, where $R_\theta$ is rotation by $\theta$ and $\rho=e^{-H/(2r)}$. Thus $-\ln|\det M|=H$. In every block choose the first coordinate vector to form $v$. Choose the $\theta_i$ independently and uniformly modulo $2\pi$. Almost surely all $2r$ complex eigenvalues are distinct and $v$ projects nontrivially onto each eigendirection, so $v$ is cyclic. Projection onto the mean of the first coordinates gives
$$
         f(k)=\frac{\rho^k}{r}\sum_{i=1}^r\cos(k\theta_i),\qquad f(0)=1.
$$
Let $K=\lceil(2r/H)\ln r\rceil$. For any fixed positive integer $k\le K$ the cosines are independent, mean zero, and bounded by one in absolute value. Hoeffding's inequality and a union bound show that with positive probability all $K$ unweighted means have absolute value at most $\sqrt{4\ln(8K)/r}$. For $k>K$ the scalar factor is at most $1/r$. Consequently there is a cyclic choice of blocks with
$$
        \sup_{k\ge1}|f(k)|\ll\sqrt{\ln(r/H)/r},\qquad
        \sum_{k\ge1}|a_k|\gg\sqrt{r/\ln(r/H)}
$$
for every absolutely summable representation $v=\sum_{k\ge1}a_kM^kv$, by applying the indicated projection. The cost diverges even when the determinant tends to one. In contrast, when the phases are roots of unity of common order $s$, $M^s$ has positive real spectrum and the separation proof in the linked note applies with determinant loss $sH$; the cyclicity used for the interior remains that of $M$.
