# A degree-uniform neutral-root factor in ordinary Salem subset sums

Let $\beta$ be any Salem number in $(1,6/5]$, with minimal polynomial $P$ of degree $d=2s+2$, and put $u=d-2$. For a scalar root $x$ of $P$ modulo any prime $p$, set $S_n(x)=\{\sum_{i<n}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}$. With an absolute effective constant $C$, every $n\ge1$ satisfies
~~~math
 e^{-C d^2\log(2d)}\min\{p,\beta^n n^u\}
       \ \le\ |S_n(x)|\ \le\
 e^{Cd}\min\{p,\beta^n n^u\}.                                         \tag{1}
~~~
The same bounds hold in characteristic zero after omitting the minimum with $p$. Consequently at the original width $n=\lceil\log_2 p\rceil$ and for $d\log(2d)=o(\log n)$,
~~~math
       \log |S_n(x)|=n\log\beta+(d-2)\log n+O(d^2\log(2d)).            \tag{2}
~~~
The error is uniform when the field and the Salem number vary with the prime. In particular the neutral conjugates contribute $(1-o(1))(d-2)\log n$ throughout this range. The fixed-source estimate previously had constants depending on the particular angle orbit. [Fixed-source Salem subset-sum bound](../../research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

## Two finite scales depending only on the degree

Choose one $z_\ell$ from each inverse pair of neutral conjugates. The $2s$ numbers $z_\ell^{\pm3}$ are distinct. In fact a torsion quotient of two distinct conjugates is impossible, since an automorphism moving one to $\beta$ would have to move both to the unique exterior root. The monic integer polynomial with roots the cubes of all conjugates has degree $d$, is separable and has measure $\beta^3$. Let $\Delta$ be the least distance between distinct cubed neutral roots. Its Vandermonde determinant has absolute value at least one by the integral discriminant. Subtract the rows of a closest pair. The difference row has Euclidean norm at most $d^{3/2}\Delta$ by telescoping powers on the circle. Each other row at a root $\gamma$ has norm at most $\sqrt d\max(1,|\gamma|)^{d-1}$. Hadamard gives $\Delta^{-1}\le d^{(d+2)/2}\beta^{3(d-1)}$.

Put $\rho=\beta^3$, $R=\operatorname{diag}(z_\ell^3)$ and $D=(z_\ell^2)_\ell$. In the real Euclidean structure of $\mathbb C^s$, for $L=\lceil 8s/\Delta\rceil+1$,
~~~math
         \sum_{j<L}|\langle w,R^jD\rangle|\ge L/(4\sqrt s)
                         \qquad(\|w\|=1).                              \tag{3}
~~~
Indeed the projection is a sum of $2s$ exponentials with those distinct cubed phases, coefficient square-sum $1/2$ and coefficient absolute sum at most $\sqrt s$. In the squared sum the diagonal gives $L/2$, and the other terms cost at most $2s/\Delta$ by the geometric-series formula. Divide the resulting lower bound $L/4$ by the pointwise upper bound $\sqrt s$.

There is a positive $M$ divisible by three for which
~~~math
 \|(z_\ell^M-1)_\ell\|\le 1/(16\sqrt s),\qquad
 A=\beta^M-1\ge\max\left(1,\frac{\beta^2}{1-\beta(\rho-1)}\right),
 \qquad M+L\le\exp(Cd\log(2d)).                                      \tag{4}
~~~
The denominator is bounded below by an absolute positive constant since $\beta\le6/5$. Also $1\le |P(1)|\le(\beta-1)^2 2^{d-2}/\beta$, so $(\beta-1)^{-1}\le2^{d/2}$. Choose a multiple $b$ of three, $b\le e^{Cd}$, already satisfying the lower bound on $\beta^b-1$. Partition the $s$-torus into $Q^s$ equal cubes in angle coordinates with $Q=\lceil 32\pi s\rceil$. Among the first $Q^s+1$ powers of $(z_\ell^b)_\ell$ two lie in the same cube. Their difference supplies $M=bj$ with $1\le j\le Q^s$. This is homogeneous simultaneous approximation; the phases need only return close to one.

## Using ordinary positions at the original multiplier

Assume first $n\ge C(M+Ls+1)$ for a sufficiently large absolute $C$. Write $m=M/3$ and $N=\lfloor(n-M)/3\rfloor$. For each $0\le i<N$ put $h_i=0$ or $1$ according as $\lfloor i/m\rfloor$ is even or odd. At sites $3i+h_i$ and $3i+h_i+M$ place opposite signs, with the positive orientation at the later site represented by $a_i=1$. At site $3i+2$ place an independently selectable sign $b_i$. These positions are disjoint. The signs coming from the preceding $M$-slab and the current slab occupy opposite residues among zero and one modulo three. Crucially, the sites
~~~math
                          3j+1\qquad(0\le j<m)                         \tag{5}
~~~
are all unused. All the sites in the construction belong to the original width $n$.

Read the pairs in descending index order. The real and neutral states obey
~~~math
 y'=\rho y+\beta^{h_i}A a_i+\beta^2 b_i,\qquad
 Z'=RZ+E_i a_i+D b_i,\quad
 E_i=(z_\ell^{h_i}(z_\ell^M-1))_\ell .
~~~
Put $B=\beta A$. For every prescribed $b_i$ and every $|y|\le B$, one can choose $a_i$ to keep $|y'|\le B$. Indeed $A\le\beta^{h_i}A\le B$ and $(\rho-1)B+\beta^2\le A$. This choice therefore leaves each $b_i$ free to control $Z$.

In a block of $L$ steps, take $w=R^LZ/\|Z\|$ for nonzero starting $Z$ and any unit vector otherwise. Prescribe the $b_i$ to give the most negative projection on $w$. By (3) their sum has projection at most $-L/(4\sqrt s)$. The real-admissible $a_i$ cost at most $L/(16\sqrt s)$ by (4). Thus, with $K=2L\sqrt s$ and $v=L/(8\sqrt s)$, the displacement from $R^LZ$ has norm at most $K$ and projection at most $-v$. It follows that the norm drops by at least $v/2$ above $T=2K^2/v+2v$, by squaring the inequality. The ball of radius $T+K$ is invariant at block ends. Use the initial remainder of fewer than $L$ steps with arbitrary real-admissible signs, costing at most $K$ in norm. Since $N\ge C Ls$, the subsequent full blocks bring any initial neutral state of norm at most $cN/\sqrt s$ into that invariant ball, with an absolute sufficiently small $c>0$. Indeed the total available drop $\lfloor N/L\rfloor v/2$ exceeds $cN/\sqrt s+K$.

For any targets $|\theta|\le B\rho^N$ and $\|\eta\|\le cN/\sqrt s$, initialize $y=-\rho^{-N}\theta$ and $Z=-R^{-N}\eta$. The signed sum then approximates $\theta$ to error $B$, and $\eta$ to error $T+K$. The bottom sites (5) improve the real error to at most $2\beta$. Their signed sums have extrema $\pm\beta A/(\rho-1)$, enclosing $[-B,B]$ because $\rho<2$. Their consecutive gaps are at most $2\beta$: for unsigned powers of $\rho\le2$ the largest gap is at most one by adjoining each translated previous set, using $\rho^j\le1+\sum_{i<j}\rho^i$. The bottom correction costs at most $m\sqrt s$ in the neutral coordinates.

Finally $B\rho^N\gg\beta^n$ since $M+3N\ge n-2$ and $A\ge\beta^M/2$. Converting each sign to its corresponding bit translates and rescales the entire set by fixed amounts. We have covered a translate of an interval of length $\gg\beta^n$ times a real $u$-ball of radius $\gg n/\sqrt s$, to errors $O(1)$ in the real coordinate and $O(T+K+m\sqrt s)$ in neutral norm. Comparing product volumes and using (4) gives
~~~math
                 |S_n(\beta)|\ge e^{-Cd^2\log(2d)}\beta^n n^u .       \tag{6}
~~~
The bottom correction is needed here because an error of size $B$ would lose a factor comparable to $\beta^M$.

For the remaining $n<C(M+Ls+1)$, one has $n^u\le e^{Cd^2\log(2d)}$. The ordinary real subset sums have maximum gap at most one and total span $(\beta^n-1)/(\beta-1)$, so their number is at least $\beta^n$. This proves (6) at these widths too.

## Passage to the prime cyclic group

A nonzero difference of native sums that reduces to zero at $x$ has norm divisible by $p$. Its contracting coordinate is at most $(1-\beta^{-1})^{-1}$ and each neutral modulus is at most $n$. The expanding coordinates in a fiber are therefore separated by at least $p(1-\beta^{-1})/n^u$. All lie in an interval of length at most $\beta^n/(\beta-1)$. This bounds the number of distinct native sums in any fiber by $1+e^{Cd}\beta^n n^u/p$, using the bound from $P(1)$. Dividing (6) by this multiplicity proves the lower bound in (1).

For the upper bound put the full conjugate coordinates in boxes of side $1/4$, with real and imaginary parts separated in complex coordinates. Two distinct algebraic integers in one box would have difference of norm strictly less than one. The expanding and contracting spans just used, and neutral spans at most $2n$, bound the number of occupied boxes by $e^{Cd}\beta^n n^u$. Reduction also bounds the answer by $p$. At the natural width in (2), $\beta^n n^u<p$ eventually throughout the indicated growing-degree range. Taking logarithms proves (2). The leading rate $\log\beta$ can still vary with the degree, and a degree-independent positive lower bound for it remains open.
