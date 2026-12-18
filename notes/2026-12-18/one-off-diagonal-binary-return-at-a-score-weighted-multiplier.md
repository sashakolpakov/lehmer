# One off-diagonal binary return at a score-weighted multiplier

Fix a positive integer $A$. At dyadic width $m=2^j$ set $u=\lceil A m/j^4\rceil$. Use the prime, retained marks $x$, and positive integer scores $S_x$ of the finite cyclic catalogue described below. Give each mark probability proportional to $S_x^{-m}$. At this random mark, take $j$ independent ordinary length-$`u`$ binary words per side. On each side combine their digit vectors using the fixed scalar weights $1,2,4,\ldots,2^{j-1}$. This produces independent uniform digit vectors $`b,c\in\{0,\ldots,m-1\}^u`$. Define
~~~math
 Q_{j,A}=\Pr\left[b\ne c,\quad
             \sum_{i=0}^{u-1}(b_i-c_i)x^i=0\ \mathrm{in}\ \mathbb F_p\right],
 \qquad L_{j,A}=-m^{-2}\ln Q_{j,A}.
~~~
Only sufficiently large $j$ are considered. Writing $d_m$ for the least degree minimizing the powered score, the following two conditions are equivalent.

1. $d_m=O(m/j^4)$ on the dyadic tail.
2. For some positive integer $A$ and finite $C>0$, every sufficiently large $j$ satisfies $Q_{j,A}\ge\exp(-C m^2/j^4)$.

Either would imply a positive uniform gap for the log Mahler measure of nontorsion algebraic units. There is also a sufficient weighted condition allowing individual probabilities below this threshold. For every fixed $A$ one has
~~~math
  \sum_{j\gg1}\frac{L_{j,A}}{\ln j}<\infty,
  \qquad
  \sum_{j\gg1}\frac{j^3 L_{j,A}}{(\ln j)^4}<\infty
            \quad\Longrightarrow\quad \inf_P\ln M(P)>0.                \tag{1}
~~~
The first sum converges unconditionally, and $Q_{j,A}=\exp(-o(m^2))$. An upper bound on the second sum for even one $A$ remains open.

## The prime, score and digit box

Let $w=8m\lceil\log_2(4m)\rceil$, $l=\lceil\log_2(4w)\rceil$, $k=1024wl^4$, and $s=\lfloor k/(4l)\rfloor$. Use the first prime $p>\max(2^k,(4w)^{4w^2})$ completely splitting all monic degree-below-$`w`$ polynomials with coefficients in $`\{-1,0,1\}`$ and constant term $\pm1$. Retain the marks of multiplicative order greater than $2w^2$ having a binary collision at width $w$ and at most $2^{s/4}$ distinct binary sums at width $s$. Group marks with identical binary partitions at width $k$, meaning that precisely the same pairs of labeled digit words have equal sums. Keep only classes of size at most $m$.

Each such class $E$ is the full set of reduced conjugates of a nontorsion algebraic unit with minimal polynomial $P$, degree $d=|E|$ and log measure $H<1/5$. The score $S_x$ for $x\in E$ is $2^d$ times the sum of absolute centered residues of the coefficients of $\prod_{y\in E}(T-y^m)$. This gives the true integer score $`2^d\|P^{[m]}\|_1`$, with roots powered with multiplicity. Every unrestricted minimum $G_m$ occurs. The number $N$ of individual marks is at most $w3^w$ by counting signed collisions and their roots. In particular $\ln N=O(mj)$. [Catalogue, score, and native lifting](the-winning-degree-partition-product-from-a-scalar-binary-return-moment.md#the-prime-and-the-scalar-moment)

For all $u\le m$ here, the digit-box equalities at $x$ and at a complex root $\alpha$ of $P$ agree. A nonzero value at $\alpha$ of a difference polynomial has nonzero integral norm of magnitude at most $(mu)^d e^{(u-1)H}<p$. If $d\ge u$, the native box has all $m^u$ different outputs. At the other extreme, if $d\le u/4$, its number of outputs is at most
~~~math
                    (1+2mu)^d e^{uH}\lt m^u
~~~
for all sufficiently large $m$, since $u\le m$ and $H<1/5$. The support bound follows by separating integer points by the field norm in the product of the conjugate coordinate disks and intervals. Thus at least one off-diagonal pair exists. Any particular ordered pair of digit vectors occurs with probability $m^{-2u}$. [Norm packing for the bounded digit box](the-winning-degree-partition-product-from-a-scalar-binary-return-moment.md#averaging-over-all-marks-at-polynomial-repetition-count)

## The cost of requesting one off-diagonal pair

Write $g_j=\ln G_{2^j}$ and $a_j=g_j/2^j$. Among the marks that admit an off-diagonal pair, let $e_j$ be the smallest excess of $\ln S_x$ over $g_j$. This set is nonempty eventually because the benchmark of degree ten belongs to the catalogue, as verified below. Comparing the weighted numerator and denominator with the terms of largest weight gives
~~~math
        \frac1N e^{-m e_j}m^{-2u}\le Q_{j,A}\le N e^{-m e_j}.           \tag{2}
~~~
If $d_m=O(m/j^4)$, take $A$ large enough that a least-degree winner has $d_m\le u/4$. Then $e_j=0$ and (2) gives condition 2, since $\ln N+2u\ln m=O_A(mj)=o(m^2/j^4)$. Conversely condition 2 and (2) imply $e_j=O_{A,C}(m/j^4)$. Its realizing label has $d<u$ since an off-diagonal pair exists.

More generally the log score of that label at width $v$ is between $vH+d\ln2$ and $vH+2d\ln2$. Testing it at $m/2$ and using its score $g_j+e_j$ at $m$ gives $2g_{j-1}-g_j\le3d\ln2+e_j$. Root squaring a winner at width $m/2$ gives $2g_{j-1}-g_j\ge d_{m/2}\ln2$. This proves condition 1 from condition 2 after shifting the dyadic index. From (2) one also gets the unconditional pointwise inequality
~~~math
       0\le a_{j-1}-a_j
        \le L_{j,A}+O_A(j^{-4}+j2^{-j}).                               \tag{3}
~~~
The scores decrease after this normalization and tend to $h=\inf_P\ln M(P)$.

If $h=0$, the degree-height estimate and the uniform $O(2^j)$ degree bound give $a_j\gg(\ln j/j)^3$ at all sufficiently large indices. Suppose the second sum in (1) converges. Adding the error in (3) preserves convergence with these weights. For $b_j=L_{j,A}+C_A(j^{-4}+j2^{-j})$, large enough for (3), the tails then satisfy $T_k=\sum_{j>k}b_j\ge a_k$. Set $v(k)=k^3/(\ln k)^4$. Summing nonnegative terms in the reverse order gives $\sum_k(v(k+1)-v(k))T_k<\infty$ on a sufficiently late tail. The degree-height bound would make its summands at least a constant times $1/(k\ln k)$, a contradiction. [Root-squaring and the degree-height lower bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

## An unconditional estimate for the same expectation

Let $H_D$ denote the least log measure of a nontorsion algebraic unit of degree at most $D$. This minimum exists once the degree bound admits a unit, by the finite coefficient bounds at bounded degree and measure. Put $D=\lfloor u/4\rfloor$. For large $m$ the degree-ten benchmark gives $H_D\le\ln(1.1763)<0.163$. A polynomial attaining $H_D$ belongs to the catalogue, even though it need not minimize the powered score. Indeed its degree $d\le D\le m$ and its native binary support at any width $t$ has size at most $(1+2t)^d e^{tH_D}$. At $t=w$, $m\ln(1+2w)/w\le1/4$ eventually, so a signed collision exists and, after trimming the initial monomial, the polynomial divides a monic signed host that splits at $p$. At $t=s$, $m\ln(1+2s)/s=o(1)$, so the support is below $2^{s/4}$ eventually. These bounds also ensure the corresponding modular tests. The conjugates reduce distinctly since $|\mathrm{disc}(P)|\le d^d e^{2(d-1)H_D}<p$. For $1\le r\le2w^2$ the nonzero norm $|N(\alpha^r-1)|\le2^d e^{rH_D}<p$ precludes low order at every reduction. The catalogue separation theorem therefore gives the full retained class of degree $d$. The same argument works for the fixed benchmark. [Separation of binary partitions and the order test](../2026-12-15/reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md#a-finite-cyclic-calculation-of-the-dyadic-coefficient)

This class admits an off-diagonal pair. Its score is at most $\exp(mH_D+2d\ln2)$, whereas $g_j\ge mH_m$ since the true winner has degree at most $m$. Inserting these bounds into (2) gives
~~~math
         0\le L_{j,A}\le H_D-H_m+O_A(j^{-4}+j2^{-j}).                  \tag{4}
~~~
Since both degree cutoffs tend to infinity, the right side tends to zero. Moreover $2^{j-C\ln j}\le D$ eventually for some fixed $C$. To sum (4), decompose $H_D-H_m$ from above into consecutive nonnegative drops $H_{2^t}-H_{2^{t+1}}$ with $\lfloor j-C\ln j\rfloor\le t<j$. Each fixed large $t$ occurs only for $t<j\le t+O(\ln t)$, so its total weight $\sum_j1/\ln j$ in this sum is bounded. All consecutive drops have finite total by telescoping. This proves the unconditional part of (1), for the very same off-diagonal experiment as in the proposed positive-gap bound.
