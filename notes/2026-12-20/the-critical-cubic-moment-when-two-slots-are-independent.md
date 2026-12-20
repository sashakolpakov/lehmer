# The critical cubic moment when two slots are independent

At an odd $n$-bit prime $p$ let $x$ have order at least $n$. Define

~~~math
   S=\left\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\right\},\quad
   s=|S|,\qquad A_t(y)=\sum_{i=0}^{t-1}y^i S .
~~~

Keep only $y\in\mathbb F_p^\times$ for which $|A_2(y)|=s^2$. For these $y$ put

~~~math
 d_y=s^{-4}\#\{(a,b)\in S^3\times S^3:a\ne b,
                  \ a_0+ya_1+y^2a_2=b_0+yb_1+y^2b_2\}.
~~~

There are at most $s$ representations of each target because the first two slots are independent. Hence $0\le d_y\le1$. Write $`N_3(L)=\#\{y:d_y\ge1/L\}`$ and $Z_3(u)=\sum_y d_y^{3+u}$, always with the two-slot condition imposed.

## A second critical exponent

Fix a nontorsion algebraic unit $\beta$ of log measure $H\le1/100$ in $K=\mathbb Q(\beta)$. For at least half the degree-one prime ideals of $K$ over the $n$-bit primes, at every sufficiently large $n$, the reductions $x$ of $\beta$ satisfy **simultaneously**

~~~math
 \boxed{\begin{aligned}
               N_3(L)&\asymp_\beta L^3
                                   &&(C_\beta\le L\le s),
               \\ Z_3(u)&\asymp_\beta 1/(u+1/\ln s)
                                   &&(0\le u\le1).
 \end{aligned}}                                                       \tag{1}
~~~

The upper bounds hold at every such reduction. Compare the [quadratic tail for two slots](the-critical-moment-of-ratios-of-binary-differences.md#what-a-small-unit-forces). Here **all** the slopes counted there have been discarded.

At the same reductions the [exceptional set calculation](how-many-geometric-sums-grow-slowly.md#the-size-of-the-exceptional-set) for three slots extends to the full range short of injectivity. For $C_\beta\le X<s^2$,

~~~math
             \#\{y\ne0:|A_3(y)|\le sX\}
                      \asymp_\beta X+(X/s)^3 .                       \tag{2}
~~~

This count includes all slopes. The two terms balance at $X=s^{3/2}$.

Fix one integer $D\ge100$. Consider the band $p^{1/(D+1)}<s<p^{1/D}$. If along unbounded bit lengths, apart from a vanishing proportion of primes at each length, all inputs in this band satisfy

~~~math
                          Z_3(0)=o(\ln s) ,                            \tag{3}
~~~

uniformly, then the infimum $h$ of positive log Mahler measures of algebraic units is at least $(\ln2)/(D(D+1))$. Indeed if it were smaller, [the choice of a power](the-critical-moment-of-ratios-of-binary-differences.md#what-a-small-unit-forces) would give one fixed unit whose reductions lie in this band at all large lengths. By the prime ideal theorem the degree-one prime ideals in the dyad number $\asymp_K 2^n/n$, and at most $[K:\mathbb Q]$ lie over any one rational prime. Thus (1) contradicts (3). This also gives the same implication if for each such input there is just one $L$ tending uniformly to infinity with $L\le s$ and $N_3(L)=o(L^3)$. These sufficient estimates remain open.

## Upper bounds and the reduction to quadratic polynomials

We use the notation and [height bounds for polynomial multiples](how-many-geometric-sums-grow-slowly.md#heights-and-polynomial-multiples). In particular $O$ is the ring of integers of $K$, $d=[K:\mathbb Q]$, and $B(F)$ is the product over embeddings of the largest coefficient modulus divided by the absolute norm of the coefficient ideal. The native set $A$ at $\beta$ has size $s\asymp_\beta e^{nH}n^b$ with $b$ the number of neutral conjugates. Its reduction is injective.

For any $y$ with a genuine collision at width three, choose a difference polynomial over $K$ of two colliding triples in $A^3$. An irreducible factor $F$ marks $y$, meaning its locally primitive reduction vanishes there. We have $`r=\deg F\in\{1,2\}`$ and $B=B(F)\ll s$. Every other such polynomial is divisible by $F$ by [the resultant bound (6)](how-many-geometric-sums-grow-slowly.md#why-at-most-three-degrees-enter), since $s^{r}B^2\ll s^4=o(p)$. Consequently

~~~math
            |A_3(y)|\asymp s^r B^{3-r},\qquad
            \max_z\#\{a\in S^3:a_0+ya_1+y^2a_2=z\}
                              \ll(s/B)^{3-r}.                         \tag{4}
~~~

For $r=1$ with two independent slots, the bound $s^2=|A_2(y)|\ll s B$ implies $B\gg s$. Thus $d_y\ll1/s$ and there are $O(s^2)$ such slopes. For $r=2$ we get $d_y\ll1/B$. The [projective count](the-critical-moment-of-ratios-of-binary-differences.md#a-projective-count-with-constants) gives

~~~math
             N_3(L)\ll \min(L^3,s^3)\qquad(L\ge1).
~~~

Also (4) for both degrees gives the upper bound in (2), since $sX<s^3$ forces a collision. The lower bound $\gg X$ follows by taking linear polynomials of height at most $c\sqrt X$ as in the [linear case](how-many-geometric-sums-grow-slowly.md#past-saturation-for-a-linear-relation).

Now take projectively distinct irreducible quadratics over $K$ of height at most $T\le s$ which have nonzero roots modulo the reduction prime. Distinct polynomials cannot share a root there, by the resultant bound $O(T^4)<p$. No root can have a two-slot collision either, since the resultant against a linear difference polynomial is $O(Ts^2)<p$ and the quadratic is irreducible. For each such root [the multiples bound (4)](how-many-geometric-sums-grow-slowly.md#heights-and-polynomial-multiples) and Cauchy–Schwarz give

~~~math
                   |A_3(y)|\le C_1 s^2 T,\qquad
            d_y\ge\frac{s^2}{|A_3(y)|}-\frac1s
                        \ge\frac1{C_1 T}-\frac1s .                    \tag{5}
~~~

It therefore suffices to get $\gg T^3$ such quadratics simultaneously at every dyadic $T$ from a large constant through $s$. For (1) use $T$ within a factor two below $L/(2C_1)$, increasing $C_1$ to at least one. Integrating the count gives

~~~math
                Z_3(u)=(3+u)\int_1^\infty
                         \frac{N_3(L)}{L^3}L^{-u}\frac{dL}L,
~~~

which gives the claimed order just as in the [two-slot integral](the-critical-moment-of-ratios-of-binary-differences.md#abelian-averaging-and-recovery-on-one-scale). For (2) when $X\ge s^{3/2}$ use $T$ within a factor two below $X/(C_1s)$. Below that range the linear contribution suffices.

## Many quadratic polynomials over a fixed field

Here is the counting statement independently of the small unit. Write $P=2^n$. For any fixed number field $K$, at each $T_0\le T\le P^{1/50}$, all but

~~~math
           O_K\left((T^{-1/2}+P^{-1/(2d)})\frac P{\ln P}\right)        \tag{6}
~~~

prime ideals of norm in $(P/2,P]$ have at least $c_K T^3$ projectively distinct irreducible quadratic polynomials over $K$ of height at most $T$ splitting with two distinct nonzero roots in the residue field. We always reduce a locally primitive representative. The threshold $T_0$ can be taken sufficiently large in terms of $K$. Summing (6) over dyadic $T$ costs a proportion $O_K(T_0^{-1/2}+P^{-1/(2d)}\ln P)$ of the number of degree-one primes in the interval. Thus one can keep at least half by increasing $T_0$. Since $s=P^{H/\ln2+o(1)}<P^{1/50}$, this is sufficient above.

Choose fixed nonzero integral ideals $I_j$ representing all classes and put $\mathfrak m=8\prod_j I_j$. Take integral triples $a,b,c$ with $a\equiv0$ and $b\equiv1$ modulo $\mathfrak m$, all embedding moduli at most $T^{1/d}$, and with $a>0,c<0$ at real places. Require $ac\ne0$. Then

~~~math
             \Delta=b^2-4ac\equiv1\bmod\mathfrak m
~~~

is totally positive. We discard zero discriminants. There are $\gg_K T^3$ triples before this discard by ordinary lattice counting in fixed boxes dilated by $T^{1/d}$. The zero discriminants cost $O_K(T^2)$ by fixing $a,b$. The height is at most $T$. As in [the projective lower bound](the-critical-moment-of-ratios-of-binary-differences.md#a-projective-count-with-constants), the triples of height at most $\delta T$ number $O_K(\delta^2 T^3)$, and each remaining projective point occurs $O_{K,\delta}(1)$ times. Keep one triple per remaining point for small fixed $\delta$.

For any fixed squarefree ideal $\mathfrak f$, the number of triples with $(\Delta)=\mathfrak f\mathfrak a^2$ is $O_{K,\epsilon}(T^{2+\epsilon})$ for each $\epsilon>0$. Here are the details.

* We have $\mathrm N\mathfrak a\ll_K T$ by the bounds on $\Delta$. There are $O_{K,\epsilon}(T^{1+\epsilon})$ ideals of these norms. Indeed the number of ideals of norm $m$ is bounded by the $d$-fold divisor function, by comparing Euler factors.
* Each principal ideal has at most $(\ln(2T))^{O_K(1)}$ possible generators with the required coordinate bounds. All their embedding log moduli are $O_K(\ln(2T))$ by the norm lower bound one, so the ratios are units in a log box of this size. Apply the unit theorem.
* For each $\Delta$ there are $O_K(T)$ choices of $b$. The nonzero product $ac=(b^2-\Delta)/4$ is fixed, with absolute norm $O_K(T^2)$. Its ideal has $O_{K,\epsilon}(T^\epsilon)$ divisors by the ordinary divisor bound on its norm raised to the power $d$. For each possible ideal $(a)$ use the same unit count and then $c$ is determined.

Taking smaller exponents in the intermediate estimates gives the claim. Drop the case $\mathfrak f=O$ to ensure irreducibility of $aY^2+bY+c$. We retain a family $\mathcal F$ of size $M\asymp_K T^3$ for large $T$. Among ordered pairs from it, the number with $(\Delta\Delta')$ a square ideal is $O_K(M^2 T^{-1/2})$ since the two squarefree parts must agree.

## Reciprocity and a weight on generators

For each prime ideal $\mathfrak p$ in the indicated range choose $j$ so that $\mathfrak p I_j=(\pi)$. By multiplying by a unit we can take all embedding moduli of $\pi$ at most $C_K P^{1/d}$. This follows by moving the logs minus their mean into a bounded fundamental domain of the unit lattice. At every dyadic place $\Delta$ is a square by Hensel's lemma at $1$, since $\Delta\equiv1\bmod 8O$, and it is positive at every real place. Both $(\Delta)$ and $(ac)$ have norm $O_K(T^2)<P/2$ for large $P$. Thus the quadratic residue symbol satisfies

~~~math
            \left(\frac{\Delta}{\mathfrak p}\right)
                            =\left(\frac{\pi}{(\Delta)}\right)
                            =:\chi_\Delta(\pi).                        \tag{7}
~~~

Indeed apply [Hilbert reciprocity, Milne, 5.10 and Theorem 5.11](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=256) to $\Delta,\pi$. At odd primes dividing $I_j$ the symbol of $\Delta$ is one by the congruence, and the other odd local factors are those of (7). The right hand side denotes the product of the odd quadratic residue symbols with their ideal multiplicities, extended by zero on nonunits modulo $(\Delta)$.

Fix $j$ and write $Z=P^{1/(100d)}$. Let $\mathcal D$ be the squarefree integral ideals of norm at most $Z$ coprime to $I_j$. Write $\phi(\mathfrak a)=|(O/\mathfrak a)^\times|$ with value one at the unit ideal, and $\mu$ for ideal Möbius. Put

~~~math
 \begin{aligned}
 G&=\sum_{\mathfrak a\in\mathcal D}1/\phi(\mathfrak a),
 \\ \lambda_{\mathfrak a}
   &=\frac{\mu(\mathfrak a)\mathrm N\mathfrak a}{G\phi(\mathfrak a)}
      \sum_{\substack{\mathfrak a\mathfrak b\in\mathcal D}}
                                      \frac1{\phi(\mathfrak b)},
 \\ W(\pi)&=\left(\sum_{\mathfrak a\in\mathcal D:\ \pi\in\mathfrak a}
                                       \lambda_{\mathfrak a}\right)^2 .
 \end{aligned}
~~~

Then $\lambda_O=1$ and $|\lambda_{\mathfrak a}|\le1$. Indeed the sum for $G$ includes all $\mathfrak b\mathfrak e$ for $\mathfrak b$ in the inner sum and $\mathfrak e\mid\mathfrak a$, and $\sum_{\mathfrak e\mid\mathfrak a}1/\phi(\mathfrak e)=\mathrm N\mathfrak a/\phi(\mathfrak a)$. At the chosen prime generators $W(\pi)=1$. In addition $G\gg_K\ln Z$. Group the ideals coprime to $I_j$ of norm at most $Z$ by radical. The sum of reciprocal norms in each group is at most the reciprocal totient of its radical, by geometric series. The total is $\gg_K\ln Z$ already on principal ideals generated by elements congruent to $1$ modulo $I_j$ with all embedding moduli in $[R,2R]$. Each such box has $\gg_K R^d$ generators for large $R$ with bounded unit multiplicity. Use disjoint scales $R=4^k$ with $(2R)^d\le Z$.

Write $[\mathfrak a,\mathfrak b]$ for ideal least common multiple. The weights satisfy

~~~math
 \sum_{\mathfrak a,\mathfrak b\in\mathcal D}
       \frac{\lambda_{\mathfrak a}\lambda_{\mathfrak b}}
                         {\mathrm N[\mathfrak a,\mathfrak b]}
   =\sum_{\mathfrak l\in\mathcal D}\phi(\mathfrak l)
          \left(\sum_{\mathfrak l\mid\mathfrak a,\ \mathfrak a\in\mathcal D}
                           \frac{\lambda_{\mathfrak a}}{\mathrm N\mathfrak a}
          \right)^2
   =\frac1G .                                                         \tag{8}
~~~

The first equality expands the norm of the gcd as a totient sum. The inner sum equals $\mu(\mathfrak l)/(G\phi(\mathfrak l))$ by grouping the defining sum by $\mathfrak a\mathfrak b$ and summing Möbius over the divisors divisible by $\mathfrak l$.

## Cancellation in complete cells

Let $\mathcal B$ be a fixed real coordinate cube dilated by $P^{1/d}$ containing all the chosen generators in the embedding space. For any integral ideal $\mathfrak q$ of norm $Q\le P$, its lattice has fundamental cells of diameter $O_K(Q^{1/d})$. Indeed its shortest vector has length at least $Q^{1/d}$ by the norm bound. The covolume is a fixed multiple of $Q$, so Minkowski's second theorem bounds its last successive minimum by $O_K(Q^{1/d})$ as well. Rounding in independent vectors gives this bound on the covering radius, so one can use Voronoi cells.

Consequently the points in $O\cap\mathcal B$ in incomplete cells at the boundary number

~~~math
                          O_K(P(Q/P)^{1/d}).                          \tag{9}
~~~

They lie in the corresponding boundary strip, which can be enlarged by a fixed amount for packing the lattice $O$. Take cells half open using translation-consistent tie breaking, so every complete cell contains one point per residue class modulo $\mathfrak q$. Applied to the indicator of $\mathfrak q$, the main term in its count is the volume of $\mathcal B$ divided by the covolume of $O$ and by $Q$, with error at most (9).

Expand $W$ and apply this last count to $\mathfrak q=[\mathfrak a,\mathfrak b]$ in each term. There are at most $O_{K,\epsilon}(Z^{2+\epsilon})$ pairs, by the ideal count above, and $Q\le Z^2$. Thus (8) gives

~~~math
                         \sum_{\pi\in O\cap\mathcal B} W(\pi)
                                 \ll_K P/\ln P.                       \tag{10}
~~~

If $(\Delta\Delta')$ is not a square ideal, consider instead the weighted sum of $\chi_\Delta(\pi)\chi_{\Delta'}(\pi)$. For each pair of weights, the term vanishes identically if the least common multiple meets any prime divisor of $(\Delta\Delta')$. Otherwise take

~~~math
      \mathfrak q=[\mathfrak a,\mathfrak b](\Delta\Delta'),\qquad
                    Q\ll_K Z^2 T^4 .
~~~

Every complete cell sums to zero by the Chinese remainder theorem. At some odd prime the exponent in the product is odd, so that factor sums to zero over the units. By (9) the total error over the weights is

~~~math
         \ll_{K,\epsilon} Z^{2+\epsilon}P(Z^2 T^4/P)^{1/d}
                 \ll_K P^{1-1/(2d)}/\ln P .                          \tag{11}
~~~

For example with $\epsilon=1$ the saving in the exponent before absorbing the logarithm is at least $(1-4/50-2/100-3/100)/d$. This also justifies the smaller error used in (10).

Finally expand the nonnegative sum

~~~math
        \sum_{\pi\in O\cap\mathcal B} W(\pi)
                    \left|\sum_{F\in\mathcal F}\chi_{\Delta_F}(\pi)\right|^2 .
~~~

Use (10) on the pairs with square product ideal and (11) on the rest. The bound is $O_K(M^2(T^{-1/2}+P^{-1/(2d)})P/\ln P)$. Each prime in this class with fewer than $M/4$ split polynomials contributes at least $M^2/4$ by (7), since none of the symbols there vanish. The selected generators are distinct for fixed $j$. Summing over finitely many $j$ proves (6), and completes (1) and (2).

The counting lemma (6) applies over any fixed number field. The implication for the uniform gap still needs a bound excluding the critical moment in (3) or the simultaneous tail lower bounds at one fixed band.
