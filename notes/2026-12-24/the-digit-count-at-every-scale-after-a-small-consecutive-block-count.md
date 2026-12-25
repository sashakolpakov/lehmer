# The digit count at every scale after a small consecutive block count

## Counting digits and the most frequent residue

Let $N=tm$ with $m,t$ positive integers, $m\ge2$. Let $p>2^{N-1}$ be prime, and take $x$ of order at least $N$ modulo $p$. Suppose the first $m$ powers have distinct readings for digits $0,\ldots,m^4$. Define

~~~math
     A=\sum_{i=0}^{N-1}\{0,x^i\},\quad S(h)=\ln|hA|,\quad S=S(1),
             \quad P=\ln p,\qquad U=t^{1/4}\ln^{3/4}(2t).
~~~

Write $R(h)$ for minus the log of the largest atom of the sum with independent uniform digits $0,\ldots,h$ at all $N$ sites.

Fix $K\ge1$. We consider the range

~~~math
                              S\le K m U                              \tag{1}
~~~

for $t$ sufficiently large depending only on $K$. The [lower bound at consecutive blocks](a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width) gives $S\gg mU$ unconditionally. Thus (1) is an upper bound of the same order, and is a hypothesis throughout.

**Theorem.** Uniformly for every integer $h\ge1$,

~~~math
           \boxed{\displaystyle R(h)\asymp_K S(h)
                    \asymp_K\min\{P,\ S+m\ln h\}.}                    \tag{2}
~~~

With constants depending only on $K$, for integers $h\ge e^U$ and $k\ge2$,

~~~math
 \boxed{\displaystyle
      \min\{c m\ln k,\ P-S(h)-C m\ln(2t)\}
              \le S(kh)-S(h)\le C m\ln k .}                         \tag{3}
~~~

In particular increasing the digit count by a factor of two in this range adds order $m$ to the log count until within $O_K(m\ln(2t))$ of $P$. The threshold for **all** residues satisfies

~~~math
                   \ln\min\{h:hA=\mathbb F_p\}\asymp_K P/m.           \tag{4}
~~~

The conclusions are conditional on the ordinary binary count (1) alone in the given digit-box setting. They do not require a record among primes or a relation between $\ln m$ and $t$. They leave open whether (1) can persist for arbitrarily large $t$.

## A recurrence without the cyclotomic degree

Put $s=S/N$ and $L=\ln(1/s)$. Then $s\asymp_K U/t$, $L\asymp_K\ln t$. Use the polynomial $G$ from the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). For a polynomial $B$ let $t_w(B)$ denote the log volume of its fitting coefficient shifts at width $w$. We have

~~~math
             \deg G\ll S/L,\qquad t_{2N}(G)\ll S.
~~~

The [bound on the entire nontorsion degree](a-three-sevenths-bound-for-binary-prefixes.md#two-consequences-for-subset-sums) gives

~~~math
       f\ll S s^{1/3}/L\ll_K m ,
~~~

where $f$ counts the nontorsion roots of $G$ with multiplicity. Every marked factor, meaning an irreducible factor vanishing at $x$ modulo $p$, has degree at least $c m$ by the digit-box argument at the consecutive width. Take one of least degree $d$. Now $f/d=O_K(1)$. The [marked divisor theorem (1)](removing-torsion-by-minimizing-over-marked-divisors.md#the-degree-after-removing-torsion) gives an integral monic divisor $B$ retaining this factor with

~~~math
                   b=\deg B\ll_K m,\qquad t_{2N}(B)\ll_K S.          \tag{5}
~~~

This step keeps the volume bound while eliminating any contribution from the degrees of roots of unity.

## The upper bound for the whole range

Use the $b$ by $N$ integer matrix $V$ of the powers modulo $B$ in the power basis. Its first $b$ columns form the identity. Let $Z=V[0,1]^N$. The number of integer points in $h Z$ is at most $(h+1)^b\mathrm{vol}(Z)$, by attaching copies of the unit cube and using the first $b$ columns. By the zonotope volume formula and Cauchy–Binet,

~~~math
        \mathrm{vol}(Z)\le\binom Nb^{1/2}e^{t_N(B)}.
~~~

Indeed the row volume of $V$ is the covolume of its integer kernel by complementary minors and surjectivity onto $\mathbb Z^b$. This kernel has basis the fitting shifts of $B$ by monic division. As evaluation modulo $p$ factors through this reading,

~~~math
          S(h)\le\min\{P,\ t_N(B)+\tfrac12\ln\binom Nb+b\ln(h+1)\}
                     \ll_K\min\{P,\ S+m\ln h\}.                     \tag{6}
~~~

Here $b\ln(\mathrm e N/b)\ll_K m\ln(2t)=o_K(S)$. This also proves the lower bound in (4), since $S=o(P)$. The upper bound follows from [the coverage estimate (3)](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#the-slope-of-the-digit-counts) and $d\gg m$.

## The cost at large digit sizes

Let $\Lambda$ be the prime kernel on these $N$ columns. Put

~~~math
   B_N(u)=\min_{M\subseteq\Lambda}
                  \{\ln\det M+u(N-\mathrm{rank}\,M)\}.
~~~

Use the greatest-rank minimizer, of codimension $r(u)$. By (5), the first bound below holds at every $u>0$ and the second at $u\ge U/2$,

~~~math
           B_N(u)\le \min\{P,C_K(S+m u)\},\qquad
                       r(u)\ll_K m\quad (u\ge U/2).                  \tag{7}
~~~

For $h\ge e^U$ we show the uniform approximation

~~~math
     \boxed{\displaystyle
             B_N(\ln h)-O_K(m\ln(2t))
                      \le R(h)\le S(h)
                      \le B_N(\ln h)+O_K(m\ln(2t)).}                 \tag{8}
~~~

For the upper bound choose $u=\ln h$. If $r=r(u)=0$ then $B_N(u)=P$ suffices. Otherwise $\det M<p$ and $M$ is saturated in $\mathbb Z^N$ by the index argument in the [doubling proof](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#when-the-lattice-rank-can-change). Project orthogonally off its span. The projected integer lattice has determinant $1/\det M$ by completing a basis of $M$ to an integer basis. It has a fundamental cell in the projected unit cube centered at zero. Indeed translating this projection by the lattice covers the projected space, by ordinary coordinate rounding, so select representatives there. Each projected reading determines the prime value by saturation. Attach a cell to each reading. The projected cube has volume at most $\sqrt{\binom Nr}$ by the zonotope formula, so

~~~math
       S(h)\le\ln\det M+r\ln(h+1)+\tfrac12\ln\binom Nr .
~~~

This gives the upper bound of (8).

For the lower bound take $u=\ln(h/t)$, which exceeds $U/2$ eventually. Write $`E=\mathrm{span}\,M`$, $r=r(u)$. By the [covering estimate in the kernel span](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#a-covering-estimate-in-the-kernel-span), $M$ has a measurable fundamental cell inside $E\cap[-5h/t,5h/t]^N$. Within any coset of $M$ the count of digit words is at most

~~~math
            \frac{(h+10h/t)^{N-r}}{\det M}\sqrt{\binom Nr}.
~~~

Indeed the translated cells have disjoint interiors up to null sets, and their union lies in a section of the enlarged cube parallel to $E$. The section volume is bounded by the volume of the orthogonal projection onto $E$, using the same zonotope bound. This argument also handles $r=0$.

For one prime reading the possible projected differences between its words and a fixed representative lie in the projected kernel. Each difference determines one $M$-coset since $M$ is primitive in $\Lambda$. After scaling by $e^{-u}$ the projected kernel is weakly stable by optimality and the differences have norm at most $t\sqrt N$. For $r>0$ apply the [stable Gaussian bound (9)](../2026-12-18/a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md) at scale $z=t\sqrt{N/r}$. Their log count is at most

~~~math
            \pi r-r\ln(1-e^{-1/(2\mathrm e z^2)})
                      \ll r\ln(2tN/r)\ll_K m\ln(2t).
~~~

For $r=0$ there is only one coset. Multiplying the two bounds and dividing by $(h+1)^N$ gives $R(h)\ge B_N(u)-O_K(m\ln(2t))$, since $N/t=m$. The change of price from $u$ to $\ln h$ costs at most $r\ln t$ by testing the same lattice. This proves (8).

By [the rank bound (6)](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#finding-a-quotient-with-few-identifications), the derivative of $B_N(v)$ is at least $d$ almost everywhere for $v\ge\ln\sqrt2$ until $B_N(v)\ge P-48ds$. Consequently (8) gives $R(h)\gg_K\min(P,m\ln h)$ for $h\ge e^U$, since both $mU$ and $P$ dominate the error by a factor tending to infinity. This proves (2) on that range.

For $1\le h<e^U$, the uniform law on $0,\ldots,h$ is a mixture of translated fair binary digits of step one or two. Partition into pairs and, when needed, one triple. A uniform triple is a uniform mixture of its three unordered pairs, followed by a fair choice on that pair. Condition on the pairs at all sites. One of the two step classes has ordinary binary log count at least $S/2$, since before scaling the two binary supports add to $A$. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) bounds the negative log largest atom on that class below by $S/192$. Scaling by one or two preserves this and adding independent terms can only decrease the largest atom. Mixing over choices of pairs proves $R(h)\ge S/192$, completing (2).

## A power of the enlargement factor at each step

The error of (8) is larger than the desired gain in one doubling. We use the quotient itself for (3).

For the upper bound set $u=\ln(h/100)$, so $u\ge U/2$ eventually. Let $\pi$ project off the minimizing span. Write $Z_0=\pi[-1/2,1/2]^N$. The projections of all words in $khA$ are contained in a translate of $kh Z_0$ and can be covered by at most $(1+8k)^r$ translates of $(h/4)Z_0$ in the projected space. Indeed take a maximal packing with translates of $(h/8)Z_0$ centered on the projections, compare volumes in the enlarged body, then double the radii. This also works in dimension zero.

Choose a digit word as representative at each selected center. Any word covered there differs from that representative by an integral vector whose projection has a real preimage of maximum norm at most $h/8$. The vector minus this preimage is in the minimizing span. Subtract a lattice vector of $M$ using the covering estimate with radius $5h/100$. This preserves the prime value and leaves an integer vector of maximum norm at most $h/8+5h/100<h/2$. Its readings lie in a single translate of $hA$. Each selected center therefore contributes at most $|hA|$ prime values. By (7) this proves the upper bound of (3).

For the lower bound take $u=\ln(kh)+2\ln t+10$. If $S(kh)<P-Cm\ln(2t)$ with $C$ sufficiently large depending on $K$, then $B_N(u)<P-48ds$ by (7), (8) and the derivative bound on $[\ln(kh),u]$. Hence $r(u)\ge d\gg m$ by [the rank estimate (6)](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#finding-a-quotient-with-few-identifications). Moreover $N(kh)^2 e^{-2u}=O(m/t^3)=o(r(u))$. Using the same Gaussian estimate with $z^2=1/(4\mathrm e\ln t)$ gives a log loss $o(r(u))$. The [exact count (7) in the free quotient](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#independent-residues-in-the-quotient) gives $S(kh)-S(h)\ge r(u)(\ln((kh+1)/(h+1))-o(1))\gg m\ln k$. If the cutoff is already exceeded then the second entry in (3) suffices.

## A smaller starting digit size

For $h\ge t^2$ put $D(h)=m+S/\ln h$. The two prices $\ln(h/t)$ and $\ln(h/100)$ are at least $(\ln h)/2$ for large $t$. The first inequality of (7) therefore gives $r\ll_K D(h)$ at both prices. In (8) the same proof gives an error $O_K(D(h)\ln(2t))$, since each term $r\ln(2tN/r)$ is at most this large and $N/t=m$. The upper increment in (3) is likewise $O_K(D(h)\ln k)$. In particular

~~~math
       \frac{R(h)}{S(h)}\longrightarrow1
                       \qquad\text{when }\frac{\ln h}{\ln t}\to\infty
~~~

under (1), since $D(h)\ln(2t)=o(S)$ and $S(h)\ge S$.
