# A lower bound at every doubling before the prime cycle fills

## The slope of the digit counts

Let $p>2^{N-1}$ be an odd prime and let $x$ have order at least $N$ modulo $p$. Put

~~~math
      A=\sum_{i=0}^{N-1}\{0,x^i\},\qquad
      S(h)=\ln |hA|,\quad S=S(1),\quad s=S/N,\quad L=\ln(1/s),
      \qquad P=\ln p .
~~~

Here $hA$ has independent digits $0,\ldots,h$. Assume $s$ sufficiently small. Take a marked factor $F$ of least degree in the [common lift theorem (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). In particular $F$ is monic irreducible integral, $F(x)=0\bmod p$, and

~~~math
          H_F=\ln M(F)\le s,\qquad
          d=\deg F\ll S s^{1/3}/L .                                  \tag{1}
~~~

**Theorem.** There are absolute constants $C,C'>0$ such that, simultaneously for integers $h\ge1$, $k\ge2$,

~~~math
     \boxed{\displaystyle
          S(kh)\ \ge\ \min\left\{S(h)+d\left(\ln k-C's\right),\quad
                         P-C S/L\right\}.}              \tag{2}
~~~

Thus the lower bound applies afresh after every change in the alphabet. For example the first doubling gains at least $(\ln 2-O(s))d$ in log size as $s\to0$, since $S=o(P)$. The single marked factor is chosen at the binary alphabet. There is also an upper bound for the first digit cap giving **every** residue,

~~~math
             \boxed{\displaystyle
                 \min\{h:hA=\mathbb F_p\}\ll p^{1/d}.}              \tag{3}
~~~

The scope includes primes with arbitrarily many more than $N$ bits. The log count in (2) may stop gaining the stated amount within $o(S)$ of $P$. In particular (2) alone does not give (3).

## When the lattice rank can change

For a width $w$ let $\Lambda_w$ be the integral kernel of evaluation at $x$ in $w$ coefficient positions. At price $u>0$ take a greatest-rank minimizing lattice $M_w$ inside $\Lambda_w$ for the cost

~~~math
           B_w(u)=\ln\det M_w+u r_w,\qquad
                   r_w=w-\mathrm{rank}\, M_w .
~~~

All determinants are Euclidean covolumes. The full lattice costs $P$. By the [submodular cost inequality](../2026-12-19/the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#the-contribution-of-the-earlier-bits) and shift invariance, $B_w(u)$ is nondecreasing and concave in integer $w$, with $B_0(u)=0$. Indeed the consecutive increments decrease by applying the inequality to two intervals differing by one shift. The costs are piecewise linear in $u$ with right derivative $r_w$, which decreases weakly with $u$. We will use the following implications:

~~~math
 \begin{aligned}
        B_N(u)\lt P/(1+d/N)&\quad\Longrightarrow\quad r_N\ge d,
        \\ u>P/d&\quad\Longrightarrow\quad r_N=0 .
 \end{aligned}                                                        \tag{4}
~~~

The argument uses the common lift as well as (1).

To prove both assertions, recall the [minimizing span properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The spans nest under both natural shifts. Once the span is nonzero, $r_w$ cannot increase with $w$. At equal successive codimensions $r_w=r_{w+1}=r>0$ with nonzero span, the first span consists of all multiples fitting at width $w$ of a primitive integral polynomial $Q$ of degree $r$ with nonzero constant term.

We claim no such equality with $0<r<d$ can occur in $N/2\le w\le 2N$. Indeed $\ln\det M_w\le P-u r<P$. The index of $M_w$ in its ambient saturation is one or $p$, since it is primitive in $\Lambda_w$ by minimality. The second choice would give determinant at least $p$. Hence $M_w$ consists of all fitting integer multiples of $Q$, using Gauss's lemma. In particular $Q(x)=0\bmod p$.

Let $G$ be the common lift containing $F$. The [shift excess estimates (5)–(6)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) give $\deg G\ll S/L$, $\ln M(G)\le s$ and $t_{2N}(G)\ll S$, where $t_v$ denotes the log volume of all fitting shifts at width $v$. By the [power bound (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width), $t_w(G^2)\ll S$. Recall that $d$ is the least degree of a marked factor of $G$. Put $J=\gcd(Q,G^2)$. It cannot vanish at $x$ since its degree is below $d$. Thus $Q/J$ vanishes at $x$, and $F^2$ divides $G^2/J$. The nonzero complementary resultant is divisible by $p^2$. But the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives

~~~math
       2P\le\ln|\mathrm{Res}(Q/J,G^2/J)|
                 \le t_w(Q)+t_w(G^2)\le P+O(S)<2P.
~~~

The lcm fits since $r+2\deg G=o(N)$. The omitted log volumes are nonnegative for integral polynomials. This contradiction proves the claim for a least-degree marked factor.

If $Q$ has leading coefficient $c$ different from one, use the volume inequality for $Q/c$ and $G^2$. In going back to the integral complementary resultant the added term is $\deg(G^2/J)\ln|c|$, at most $(w-r)\ln|c|=t_w(Q)-t_w(Q/c)$. Thus the displayed bound applies to primitive $Q$ as well.

For the first implication in (4), $B_{N+d}(u)<P$ by concavity. Hence every codimension from $N$ through $N+d$ is positive. If $r_N<d$, the span at $N$ is nonzero, and there must be an equality of successive codimensions in this interval, a contradiction. For the second, $u>P/d$ implies $r_w<d$ at every width. In the interval from $\lceil N/2\rceil$ to $N$ the spans are nonzero and some codimension must reach zero since $d=o(N)$. It stays zero.

## A covering estimate in the kernel span

Let $M=M_N$ at price $u$, with real span $E$. Every rank-$`j`$ sublattice of its dual in $E$ has determinant at least $e^{-uj}$. Indeed every primitive quotient of $M$ of rank $j$ has determinant at most $e^{uj}$ by comparison with its kernel in the minimum. Dualize and use saturation.

It follows that $M$ covers $E$ in the maximum norm with radius at most $5e^u$. Here is a short proof from [Letwin, Reis and Rothvoss, Theorem 4.1](https://hexagonmath.org/pdf/2612.01564v1#page=12). Use their theorem inside $E$ for the lattice $e^{-u}M$, whose dual has all subdeterminants at least one. A zero span is immediate.

On $[-1,1]^N$ take the product $g$ of the factors $\cos(\pi x_i/2)$, zero outside. Its squared integral is one. Draw $y\in E^\perp$ with density given by the integral of $g^2$ along $y+E$. Normalize the restriction $g(y+\cdot)$ to unit square integral on $E$, calling it $g_y$. It is nonnegative Lipschitz, supported on the convex body $D_y=([-1,1]^N-y)\cap E$ for almost every sampled $y$. By Fubini, the mean matrix of integrals of $`\nabla_E g_y\,\nabla_E g_y^{\mathsf T}`$ is $(\pi^2/4)$ times the identity on $E$, by restriction of the full product integral. Hence a finite sample exists with average matrix at most $4$ times the identity, by the law of large numbers in this fixed dimension.

Dilate the sampled functions and bodies in $E$ by two, renormalizing the functions. The average matrix is now bounded by the identity. The cited theorem gives covering by the lattice plus four times the Minkowski average of the original $D_y$. This average lies in a translate of $[-1,1]^N$. To remove the translation without leaving $E$, include each sampled $y$ and $-y$ equally often before applying the theorem. Symmetry preserves the matrix bound and the average then lies in the centered cube. Rescaling proves the claimed bound.

For $u=P/d+1$, (4) gives $M=\Lambda_N$. For any target residue take an integer preimage. Subtract a lattice vector to bring the preimage within $5e^u$ of the center of $[0,h]^N$. This works for all $h\ge10e^u$, proving (3).

## Finding a quotient with few identifications

Fix an integer $j\ge1$. We prove the following assertion about projections. If

~~~math
        S(j)\le P-C_0 S/L,                              \tag{5}
~~~

for a sufficiently large absolute $C_0$, there is a free quotient of rank $r\ge d$ in which each prime value with digits through $j$ has at most $e^{r/100}$ readings. When $r<2d$ we will have a much smaller loss of $\exp(O(rs))$. Each quotient reading determines its prime value. This distinction lets us get the coefficient of $d\ln k$ uniformly even close to the cutoff.

Put $v=\ln j+(L+\ln L)/2$. By the [price estimate (1)](a-larger-price-at-every-digit-cap-by-separating-cyclotomic-directions.md#an-approximation-by-the-lattice-minimum),

~~~math
                         B_N(v)\le S(j)+O(S/L).
~~~

For $u\ge v$ the codimension $r_N(u)$ is at most $C_2 S/L$. Indeed at $v_0=(L+\ln L)/2$ the same estimate for $j=1$ gives $v_0 r_N(v_0)\le B_N(v_0)\le S+O(S/L)$. Use monotonicity in price.

Put $W=N+\lceil 2 C_2 S/L\rceil+2$. At price $u_0=\ln\sqrt2$ the span at $N$ is nonzero. It stays nonzero at all higher prices. Since $r_{w+1}\le r_w$ for $w\ge N$ at each of those prices, the difference $B_{w+1}-B_w$ has nonpositive right derivative there. At $u_0$ each such width increment is at most $48s$ by concavity in width. Consequently for every $u\ge u_0$,

~~~math
              0\le B_{w+1}(u)-B_w(u)\le48s\qquad(w\ge N).             \tag{6}
~~~

In particular $B_W(v)\le S(j)+O(S/L+s(W-N))$. If $B_W(u)<P-48ds$, then $B_{W+d}(u)<P$, and the argument of (4) gives $r_W(u)\ge d$ since $W+d\le 2N$ eventually. The same argument with $W$ replaced by $N$ gives $r_N(u)\ge d$ whenever $B_N(u)<P-48ds$. These estimates have no error growing with the bit length of the prime.

Take a large absolute constant $C_3$, and put

~~~math
        b_1(u)=C_3 N j^2e^{-2u},\qquad
        b_2(u)=s^{-2}N j^2 e^{-2u}.
~~~

Under (5) there exists a price $u\ge v$ with

~~~math
       r_W(u)\ge d,\qquad r_W(u)\ge b_1(u),\qquad
                  r_W(u)\ge\min(2d,b_2(u)).
~~~

Indeed $B_W(v)<P-48ds$ for $C_0$ sufficiently large. If no such price exists, integrate up to the first price where $B_W$ reaches $P-48ds$. It eventually reaches $P$ since the full lattice costs $P$ and every positive codimension costs at least the price. Before the first crossing the right derivative $r_W(u)$ is at least $d$ but less than the sum $b_1(u)+\min(2d,b_2(u))$. The increase in the cost is therefore at most

~~~math
     \int_v^\infty (b_1(u)+\min(2d,b_2(u)))\,du
          \ll S/L+d(1+L+\ln^+(S/(Ld)))\ll S/L .
~~~

Here $N j^2e^{-2v}=S/L$, and (1) gives $dL\ll S s^{1/3}=O(S/L)$. We used $\ln^+(z)=\max(0,\ln z)$. This contradicts the required increase for $C_0$ sufficiently large.

At the chosen price some $N\le w<W$ has $r_w=r_{w+1}=r$, since $r_N\le C_2 S/L$ and the codimensions do not increase. In particular $r\ge r_W\ge\max(d,b_1(u),\min(2d,b_2(u)))$. The minimizing lattices at these widths consist of the fitting shifts of the **same** primitive polynomial $Q$ of degree $r$. Indeed the first span and its shift together have the full dimension of the second, and both lattices are saturated since their determinants are less than $p$. The log shift volume increment is the log norm of a residual of the form $Q$ times a monic polynomial, hence is at least $\ln M(Q)$ by Jensen and Parseval. By (6) this is at most $48s<\ln 2$. Thus both extreme coefficients of $Q$ are units. Choose the monic sign.

Project off the minimizing span at width $w$. The projected integer lattice $D$ has rank $r$, and **every $r$ consecutive columns form a lattice basis**. This follows by identifying the quotient with $\mathbb Z[T]/(Q)$ and using that multiplication by $T$ is invertible. The projected prime kernel is weakly stable after scaling by $e^{-u}$, meaning every sublattice has determinant at least one, by [the minimizing property](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

Use only words on the first $N$ sites, padding by zeros. For each prime reading with digits through $j$, subtract one representative. The scaled projected differences have squared norm at most $R^2=Nj^2 e^{-2u}\le r/C_3$, with $R^2\le r s^2$ if $r<2d$. By [the stable Gaussian bound (9)](../2026-12-18/a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md), from [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19), their log count is at most

~~~math
             \frac{\pi R^2}{z^2}-r\ln(1-e^{-1/(2\mathrm e z^2)}).
~~~

Take a small fixed $z$ and then $C_3$ sufficiently large to make this at most $r/100$. If $r<2d$, take $z^2=1/(4\mathrm e L)$ to get $O(r s^2 L)=O(rs)$. Conversely each projected reading has just one prime value by saturation.

## Independent residues in the quotient

Let $D$ be any free abelian group of rank $r$ generated by a finite list of columns $v_1,\ldots,v_N$. Write $\mathcal A$ for their binary sums. For all positive integers $h,k$ we claim the **exact** inequality

~~~math
                   \frac{|kh\mathcal A|}{|h\mathcal A|}
                       \ge \left(\frac{kh+1}{h+1}\right)^r .          \tag{7}
~~~

First, reducing the cap on a single column from $h$ to $h-1$ retains at least $h/(h+1)$ of the readings, whatever the caps on the other columns. Indeed the list of translates $B+jv$ for $0\le j\le h$, with $B$ the sum on the other columns, contributes nonincreasing numbers of new points. Translating the new points at step $j$ back by $v$ injects them into the new points at step $j-1$.

For a prime $q$, select $r$ columns forming a basis modulo $qD$. For each tuple $b$ of residues $0,\ldots,q-1$ on these columns, reduce the cap by one exactly on the selected columns with nonzero residue. The resulting set has at least

~~~math
                       |h\mathcal A|(h/(h+1))^{|\mathrm{supp}\,b|}
~~~

readings. Multiply these readings by the scalar $q$ and add the combination with coefficients $b$. All outputs fit the digit cap $qh$. They are distinct within a tuple by torsion freeness and between tuples by reduction modulo $qD$. Summing gives the gain

~~~math
            \left(1+(q-1)\frac{h}{h+1}\right)^r
                              =\left(\frac{qh+1}{h+1}\right)^r .
~~~

Apply this successively to the prime factors of $k$, including repetitions, updating the cap each time. The factors telescope, proving (7). Equality is attained on a basis.

## Choosing a basis that is cheap to erase

Return to the projection above with $j=kh$. If (5) fails the second entry of (2) suffices. Otherwise let $\mathcal A$ be the binary sums of the first $N$ projected columns. Thus

~~~math
          |h\mathcal A|\ge |hA|,\qquad
          |kh\mathcal A|\le e^{r/100}|khA| .
~~~

If $r\ge2d$, (7) suffices. Indeed $\ln((kh+1)/(h+1))\ge\ln((k+1)/2)\ge(\ln k)/2+\ln(3/(2\sqrt2))$ for $k\ge2$. The log loss $r/100$ is smaller than the extra term $r\ln(3/(2\sqrt2))$. This leaves a gain of at least $d\ln k$.

It remains to treat $d\le r<2d$, so the log loss at cap $kh$ is $O(rs)$. If $h\ge1/s$ use (7) directly, since $\ln((kh+1)/(h+1))\ge\ln k-1/h$. For $h<1/s$ partition the first $N$ sites into $b=\lfloor N/r\rfloor$ disjoint consecutive bases of size $r$, and possibly a remainder. Write $D_i$ for the sumset on deleting basis $i$ at cap $h$ in the quotient. We have

~~~math
                 \sum_{i=1}^b \ln\frac{|h\mathcal A|}{|D_i|}
                                    \le \ln |h\mathcal A| .
~~~

Indeed take a uniform point in the full sumset. Represent it by the lexicographically first tuple of block readings with that sum, ordering the finite possibilities on each block arbitrarily and including any remainder. On every sublist the restricted tuple is first among tuples for its partial sum, since otherwise replacing it would improve the full tuple. Thus on deleting block $i$ the entropy of the remaining tuple is at most $\ln |D_i|$. By the entropy chain rule and conditioning, summing over the deletions counts the full tuple entropy at least $b-1$ times. This proves the inequality.

The logarithm of $|h\mathcal A|$ is at most $S(h)+O(rs)$ by the same multiplicity estimate. In this range $S(h)\ll S$. Indeed the price estimate at caps $1$ and $h$ shows that their difference is at most $O(S/L)+(\ln h)r_N((L+\ln L)/2)$. At this starting price the codimension is $O(S/L)$ by the estimate for the cost itself, and $\ln h\le L$. Since $b\ge N/(2r)$, one basis therefore has

~~~math
                    \ln|D_i|\ge\ln|h\mathcal A|
                        -O(rs).
~~~

Multiply all elements of $D_i$ by the scalar $k$ and use the erased basis to add all $k^r$ residues with digits $0,\ldots,k-1$. All outputs lie in $kh\mathcal A$ and are distinct by reduction modulo $kD$. This gives the same log gain $r(\ln k-O(s))$ as in the large-$`h`$ case. Transferring to the prime costs another $O(rs)$ in the logarithm. The resulting factor of $r$ is positive for small $s$, so $r\ge d$ proves (2).
