# Reciprocals of ordinary interval sums at sublogarithmic width

In the first $w$ powers of $x$ starting at $1$, write
~~~math
 B_{a,j}(x)=x^a(1+x+\cdots+x^{j-1}),\qquad 0\le a\le w-j .
~~~
Let $R_w(x)$ consist of all sums formed by choosing **at most one reciprocal** $1/B_{a,j}(x)$ of each interval length $1\le j\le w$. Omit zero denominators. Every denominator is an ordinary binary subset sum in the original window. Put $Q=\ln p$.

For **every fixed nontorsion algebraic unit** $\alpha$, on a density-one set of rational primes, all scalar reductions $x$ of $\alpha$ satisfy
~~~math
 |R_w(x)|\gg p/(\ln p)^8,\qquad w=(1+o(1))Q/\ln Q .                    \tag{1}
~~~
This holds at sources of arbitrarily small positive logarithmic Mahler measure if any exist. The same estimate holds at **every** large prime for all but $O(p/(\ln p)^6)$ multipliers in $\mathbb F_p^\times$. The number of original binary sums at this sublogarithmic width is always at most $2^w=p^{o(1)}$.

At the same asymptotic width, allowing at most $O(\ln\ln p)$ reciprocals per length gives **all of $\mathbb F_p$**, using pairwise distinct interval sums. This holds at the same fixed sources on density-one primes and with the same exceptional count for multipliers at each prime.

Keeping the original one-per-length constraint, seven groups give full coverage at $(7+o(1))Q/\ln Q$ sites by (3). For the near-full count (1), the coefficient one is sharp. There are at most $w-j+2$ choices at length $j$, including skipping it. Thus $|R_w|\le(w+1)!$, and reaching $p^{1-o(1)}$ residues requires $w\ge(1-o(1))Q/\ln Q$. In particular no unbounded degree or small-measure hypothesis is needed for sharpness at every fixed source.

## Private poles at successive lengths

Take $L=\lfloor w/\ln w\rfloor$ and restrict the lengths to $L\le j\le w-L$. Choose the numerator $0$ or $\alpha^{-a}$, $0\le a<L$, over each denominator $Z_j=1+\alpha+\cdots+\alpha^{j-1}$. This fits in the original window. All
~~~math
                             (L+1)^{w-2L+1}                             \tag{2}
~~~
sums are distinct in $\mathbb Q(\alpha)$ for sufficiently large $w$.

Indeed, for all sufficiently large $j$, $\alpha^j-1$ has a primitive prime ideal divisor. At this ideal $\alpha$ has exact multiplicative order $j$, so $Z_j$ vanishes, all the $Z_i$ for $1\le i<j$ are units there, and the $L+1$ possible numerators at $j$ have pairwise distinct residues. Given two choices, consider the greatest length at which they differ. Their difference has negative valuation at the primitive ideal for this length. This proves (2) without imposing coprimality on the lengths. [Postnikova and Schinzel, Theorem 1](https://www.mathnet.ru/links/9d056bfebb556fa13430993941067601/sm3975_eng.pdf#page=1)

## Reduction at the same multiplier

On $X<p\le2X$, put $U=\ln(2X)$ and choose
~~~math
                       w=\left\lceil\frac{U}{\ln U-3\ln\ln U}\right\rceil .
~~~
Then $w\sim Q/\ln Q$ uniformly and the logarithm of (2) is at least $U$ for all sufficiently large $X$. In fact $\ln L=\ln U-2\ln\ln U+o(1)$, and removing the $2L$ end lengths costs $O(w)$ in the logarithm. Select $K=\lfloor X/U^8\rfloor$ of these choices before seeing the prime. For a pair, clear denominators with the common factor
~~~math
             T^{L-1}\prod_{j=L}^{w-L}(1+T+\cdots+T^{j-1}).
~~~
The resulting difference is an integer polynomial of degree $O(w^2)$ and coefficient length at most $2w^{w+1}$. It has nonzero value at $\alpha$ by (2); the logarithm of the absolute norm of this value is $O(d w\ln(2w)+H w^2)$, with $d=\deg\alpha$ and $H=\ln M(\alpha)$. Thus each pair contributes $O_\alpha(U)$ prime–root incidences in the dyad where the two choices agree. The primes where some denominator vanishes cost only $U^{O_\alpha(1)}$, by the same norm bound for the individual $Z_j$.

Outside $O_\alpha(KU)$ dyadic primes the number of colliding unordered pairs is at most $K$ at every scalar root, by summing the pair counts. Cauchy–Schwarz then gives $|R_w(x)|\ge K/3$ at every such root. This proves (1). The same prime set may serve every fixed source, with the starting width depending on the source, by a diagonal choice over their countable list.

For the claim at each individual prime, perform the same selection with $U=Q$ and $K=\lfloor p/Q^8\rfloor$. Every cleared difference is nonzero even as a polynomial modulo $p$. To see this, take a primitive $j$th root of unity in $\overline{\mathbb F}_p$ for the largest differing length $j$. In the uncleared rational functions the difference has a pole there. The earlier denominators are regular, the two numerators are different, and $p>w$. Subsequent identical terms cancel before the pole test. Each difference therefore vanishes at only $O(w^2)$ scalar inputs. The denominator roots and zero cost another $O(w^2)$ inputs. The collision count now discards $O(Kw^2)=O(p/Q^6)$ multipliers and gives the same lower bound on $|R_w|$ at all the others.

## Covering every residue with disjoint starting positions

On the same dyad instead take $w=\lceil U/(\ln U-5\ln\ln U)\rceil$, $J=\lceil512\ln U\rceil$, and $L=\lfloor w/(J\ln w)\rfloor$. For the initial family use lengths $L\le j\le w-JL$ and starting positions $0\le a<L$. There are $(L+1)^{w-JL-L+1}$ native choices. Its logarithm exceeds $U$ eventually, because $\ln L=\ln U-3\ln\ln U+O(1)$ and $JL\ln L=O(w)$. The same two sieves apply, with the same degree and coefficient bounds. Write $A$ for its set of modular outputs. Thus $p/|A|=K_0\ll U^8$. Every member of
~~~math
                      \sum_{t=0}^{J-1}x^{-tL}A
~~~
uses at most one reciprocal of each length from each starting range $tL\le a<(t+1)L$. The intervals fit inside the first $w$ sites. Their nonzero values are pairwise distinct at fixed-source reductions for all large primes. At distinct lengths their native values have different valuation at the largest length's primitive ideal, and at equal lengths the distinct starting powers differ. The log norm of a difference of two interval sums is at most $d\ln(2w)+wH=o(U)$. At an individual prime inputs with any repeated interval values cost $O(w^5)$ additional multipliers by polynomial root counts.

The powers $1,x^L,\ldots,x^{(J-1)L}$ are dissociated at every sufficiently large scalar reduction of a fixed source. Indeed some conjugate of $\alpha$ has modulus greater than one, so for large $L$ its $L$th power has modulus at least two. A nonempty signed relation among the indicated powers is impossible there by dominance of its leading term. Its value has log absolute norm at most $d\ln J+JLH=o(U)$, too small to vanish at a reduction. For the individual-prime assertion, the $3^J-1$ signed polynomials are nonzero as polynomials modulo $p$ and their degrees are at most $JL$. The exceptional count $3^J JL=U^{O(1)}$ is absorbed by $O(p/U^6)$. Reversal and multiplication by a nonzero scalar preserve dissociation.

For completeness, for the uniform law $\nu$ on $A$, a dissociated set of nonzero frequencies has at most $16\ln K_0$ elements $b$ with $|\widehat\nu(b)|\ge1/2$. Write $e_p(y)=e^{2\pi i y/p}$ and rotate each such character by a unit complex number $c_b$ so its real part has mean at least $1/2$ on $A$. The product $P(y)=\prod_b(1+\frac14\Re(c_b e_p(by)))$ has ambient mean one by dissociation. Since $\ln(1+u/4)\ge u/4-1/16$ for $|u|\le1$, Jensen gives $\ln K_0\ge\ln\mathbb E_A P\ge\mathbb E_A\ln P\ge (\# b)/16$. This is the large-spectrum bound in the normalization needed here.

For each nonzero frequency $b$, apply the bound to $b x^{-tL}$, $0\le t<J$. Apart from any two reserved factors, the product of the Fourier magnitudes of the dilated laws is at most $2^{-J+2+16\ln K_0}$. Parseval and Cauchy–Schwarz bound the sum over $b$ of the two reserved magnitudes' product by $K_0$. Thus the independent sum has relative pointwise error from uniform bounded by
~~~math
                          K_0\,2^{-J+2+16\ln K_0}=o(1).
~~~
Every residue occurs. Full coverage here uses up to $J$ reciprocals per length. The factorial lower bound preceding (2) applies to the separate family that permits just one.

## Full coverage with one reciprocal per length

The original, one-per-length family itself satisfies
~~~math
               R_w(x)=\mathbb F_p,\qquad w=(7+o(1))Q/\ln Q              \tag{3}
~~~
at all scalar reductions of each fixed nontorsion unit on a density-one set of primes. At each individual large prime it holds for all but $O(p/(\ln Q)^2)$ multipliers. The lower counting coefficient for full coverage is one; (3) gives coefficient seven.

To prove this, continue using $U=\ln(2X)$ on a dyad and use $U=Q$ in the individual-prime argument. Put
~~~math
 v=\left\lceil\frac{U}{\ln U-4\ln\ln U}\right\rceil,\quad
 l=\lfloor v/\ln v\rfloor,\quad h=\lceil\ln\ln U\rceil,\quad
 T=\lfloor U/(\ln U)^3\rfloor .
~~~
Use seven disjoint consecutive groups of $v$ interval lengths each, starting at length $l$. Each length initially allows starts $0\le a<l$ or skipping. At every group the native mixed choices are distinct by the same primitive-ideal proof, and $(l+1)^v>e^U$ eventually. The final starts are $a+th$ with $0\le t<T$; thus width $w=7v+2l+hT$ accommodates every interval and has the asymptotic size in (3).

Per group set $K=\lfloor X/U^2\rfloor$, or $\lfloor p/Q^2\rfloor$ at an individual prime. The fixed-source cleared differences have log norm $O_\alpha(w^2+w\ln w)$, so each accounts for only $O_\alpha(U/(\ln U)^2)$ prime–root incidences in a dyad. The collision sieve discards $O_\alpha(X/[U(\ln U)^2])=o(X/U)$ primes across the seven groups. At a given prime summing the degree bound over pairs costs $O(Kw^2)=O(p/(\ln Q)^2)$ exceptional inputs per group. Denominator roots cost $O(w^2)$ further inputs. Therefore each group's modular output set $A_i$ has $K_i=p/|A_i|\ll U^2$ simultaneously.

Give each group the law of $x^{-th}a$ for independent uniform $a\in A_i$ and $0\le t<T$. The independent sum of these seven laws belongs to $R_w$, since the groups have disjoint lengths and rotation changes only the starts. The frequency set $bx^{-th}$ over $0\le t<T$ is dissociated for each $b\ne0$ at every fixed-source reduction for large primes, by the preceding dominance and norm argument with $h\to\infty$ and $hT=o(U)$. At individual primes the extra cost for dissociation is at most $3^T hT=e^{o(Q)}$ multipliers.

The sharper form of the same elementary character argument gives
~~~math
              \sum_{b\in D}|\widehat\nu(b)|^2\le4\ln(p/|A|)
~~~
for every dissociated set $D$ and uniform law $\nu$ on $A$. In the product proof replace $1/4$ in each factor by $r_b/2$, where $r_b=|\widehat\nu(b)|$, and use $\ln(1+y)\ge y-y^2$ for $|y|\le1/2$. The contribution to the average logarithm is at least $r_b^2/4$. By Cauchy–Schwarz the rotated mixture in each group has every nontrivial Fourier coefficient at most $(4\ln K_i/T)^{1/2}=U^{-1/2+o(1)}$. For two groups reserve their full Fourier square sums, bounded by $K_i$ by convexity and Parseval. Summing their product by Cauchy–Schwarz costs $O(U^2)$, while the other five groups contribute $U^{-5/2+o(1)}$. The relative error at every residue is consequently $O(U^{-1/2+o(1)})$, proving (3).

## Two fixed denominators at a small Salem source

Let $1<\lambda<\sqrt2$ be a fixed Salem number of degree $d$. Choose fixed $j>k$ with $j$ above its primitive-divisor threshold. The two distinct reciprocals of the original endpoints $Z_j$ and $Z_k$ have **nonintegral difference** by the primitive-ideal argument. At every sufficiently large scalar reduction, let $m_2$ be the first width at which these two reciprocals both lie in one translate of the ordinary binary word set. Let $m_{\rm all}$ be the first ordinary width representing every residue. Then
~~~math
                    0\le m_{\rm all}-m_2=O_{\lambda,j,k}(1).           \tag{4}
~~~
Indeed, a hit implies $Z_k-Z_j-Z_j Z_k u=0$ at the reduction for some signed word $u$ of width $m_2$. The native algebraic integer on the left is nonzero by nonintegrality of $1/Z_j-1/Z_k$. At the expanding place its modulus is $O_{\lambda,j,k}(\lambda^{m_2})$, at the contracting place it is bounded, and at each of the $d-2$ unit-circle places it is $O_{\lambda,j,k}(m_2+1)$. Thus $p\le C_{\lambda,j,k}(m_2+1)^{d-2}\lambda^{m_2}$. The fixed-source full covering theorem gives $m_{\rm all}=(Q-(d-2)\ln Q)/\ln\lambda+O_\lambda(1)$. Using $m_2\le m_{\rm all}=O_\lambda(Q)$ in the norm inequality proves (4). [Small Salem covering theorem](../2026-12-15/when-two-short-subset-counts-predict-the-last-missing-residue.md)

Thus these two specified original endpoints already detect the full ordinary coverage width at every large scalar prime of the fixed Salem source. Equation (1) gives rapid growth for sums of reciprocals. Transferring that growth to ordinary binary sums at the original multiplier remains open.
