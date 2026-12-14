# Which short changes of an ordinary word identify their position at every cut?

Let $\alpha$ be a reciprocal nontorsion algebraic unit of degree $d$. There are $a$ ordinary binary positions $1,\alpha,\ldots,\alpha^{a-1}$. Fix a window of $m$ positions, with $2\le m\le a$. Write $A=a-m$, $M=m-1$ and $\theta=67/600$. Suppose

```math
                        d>4\sqrt{AM}+2M.                              \tag{1}
```

For **every** initial binary word and **every** starting position $0\le i\le A$, consider the $2^{m-1}$ edits that change position $i$, may change the next $m-1$ positions, and fix all other positions. At least a fraction $1-2^{1-\theta(m-1)}$ of these edits have an endpoint that uniquely identifies both the start and the entire edited word among **all** edits of this type at all starting positions. The candidate window may touch or overlap the true one. At an original prime input with the same ordinary equality partition, this holds directly for the sums in $\mathbf F_p$. The initial word can vary arbitrarily.

There is also an estimate through the **full degree**. Along any sequence with $d\le a$ and $d^2/(a\ln(2a))\to\infty$, choose the start and its edit uniformly, with $1\le m\le d$. The endpoint determines their combined information up to an absolute constant: its Shannon entropy is at least $(m-1)\ln2+\ln(a-m+1)-O(1)$. If both $m$ and $d-m$ tend to infinity, the loss tends to zero and the fraction of uniquely identified edits tends to one at every cut, uniformly in the initial word. This includes $a=d\lceil\ln d\rceil$.

The shifts that do allow a coincidence supply a positive test for growth on the **whole** word. Normalize each short polynomial to have nonzero constant coefficient. At the factorial widths $a=d\lceil\ln d\rceil$, take $m-1\le d^2/(64a)$. If two observed positive delays of normalized signed two-window returns have gcd at most $Cd$ for a fixed $C$, then a fraction bounded below by an absolute constant times $1/C$ of all $a$ positions have distinct subset sums. The same conclusion follows from one observed delay at most $Cd$. Both delays may instead lie near the far end of the word. Neither the signs nor the local patterns have to agree across the two observations.

## The exact set of normalized rational delays

Let $\mathcal T$ consist of $0\le t\le A$ for which $\alpha^t=R_t(\alpha)$ for some rational function over $\mathbf Q$ whose numerator and denominator have degree at most $M$ and nonzero constant coefficients. Here and below the degree of a reduced function is the larger degree of the two polynomials. At any such $t$ the function is unique by cross multiplication and $2M<d$.

If $\mathcal T$ has a positive member, put $b=\gcd(\mathcal T)$. There is one reduced rational function $R=B/C$, regular and nonzero at zero, of degree $1\le v\le M$, such that

```math
 \begin{split}
 \alpha^b&=R(\alpha),\qquad b\ge d-v,
 \\ \mathcal T&=\{kb:k\ge0,\ kb\le A,\ kv\le M\},\qquad R_{kb}=R^k.
 \end{split}                                                        \tag{2}
```

In particular the gcd is itself an observed **rational** delay. The original signed tests may see a proper subset.

To prove (2), put $F_t=X^t/R_t$. Its order at zero is exactly $t$. All conjugates of $\alpha$ are regular for every $F_t$ and give value one. If two of their divisors were independent over the rationals, consider the $(L+1)^2$ integers $it+ju$ for $0\le i,j\le L$, where $t,u$ are the two delays. Two of these indices give a nonzero difference $(r,s)$ with $|rt+su|\le 2A/L$ and $|r|,|s|\le L$, by sorting the integers including repetitions. The nonconstant rational function $F_t^rF_u^s$ has degree at most $2A/L+2ML$ and takes the value one at $d$ distinct conjugates. With $L=\lceil\sqrt{A/M}\rceil$ this contradicts (1). Thus all nonzero divisors lie on the same rational line. This is the two-divisor counting argument specialized to normalized windows. [Divisor counting proof](the-possible-degrees-of-a-common-gcd-for-many-two-block-tests.md#counting-common-solutions-at-higher-rank)

Choose integers $c_t$ with $\sum c_t t=b$ and put $F=\prod F_t^{c_t}$. Its order at zero is $b$, so $F_t/F^{t/b}$ has zero divisor. Its value at $\alpha$ is one, hence it is identically one. Put $R=X^b/F$. This is regular and nonzero at zero, and each $R_t=R^{t/b}$. A reduced $`k`$th power has degree $kv$. If $v=0$ then $\alpha^b$ is a rational unit, forcing torsion. Thus $v\ge1$. Conversely every power satisfying the two displayed inequalities qualifies. Finally $X^b C-B$ is nonzero by its constant term, vanishes at $\alpha$, and has degree at most $b+v$, proving the bound on $b$.

## An edit that can be recognized at every starting position

Reciprocity gives $R(X)R(1/X)=1$. Indeed the equality holds at $\alpha$ since $\alpha^{-1}$ is conjugate to $\alpha$, and the cleared difference has degree at most $2v<d$. Since $R$ has neither zero nor pole at zero it has neither at infinity. Both $B,C$ therefore have degree $v>0$. No irreducible factor of either can be reciprocal: its inverse roots would be both zeros and poles of $R$. Choose one irreducible factor from each polynomial, with roots $\beta_B,\beta_C$ respectively.

At each of these roots every interval of $w$ powers contains at least $\theta w$ positions with distinct binary sums. For a nonunit algebraic number, any signed return would give a monic polynomial with unit constant term after removing a monomial and a sign. For a nonreciprocal algebraic unit, Smyth's theorem gives measure greater than $13/10$, and the selection bound $0.67w/\lceil\ln(23)/(2\ln M(\beta))\rceil$ gives $\theta w$ since $(13/10)^{12}>23$. Multiplication by an initial power preserves the conclusion. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Selection bound](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

For a fixed initial word, an edit at $i$ changes the endpoint by $\alpha^i E(\alpha)$. The constant coefficient of $E$ is the prescribed sign $\pm1$. Each subsequent coefficient is independently zero or the prescribed sign at that position. At either auxiliary root the proportion of patterns with $E(\beta)=0$ is at most $2^{-\theta(m-1)}$. Condition on all choices outside the dissociated positions in the last $m-1$ sites. At most one assignment of the remaining choices works, since reversing any of the binary signs preserves distinctness.

Suppose two such edits, with polynomials $E,G$, coincide at starts $i<j$. Then $t=j-i\in\mathcal T$ and the uniqueness of $R_t$ gives $E/G=(B/C)^{t/b}$ identically. Thus $B\mid E$ and $C\mid G$. A pattern avoiding both auxiliary roots therefore identifies its start against all competitors at once. At the same start all patterns are distinct by $m\le d$. If $`\mathcal T=\{0\}`$, every edit identifies its position. This proves the asserted uniform fraction. In particular the collection of edits about any single word has at least $(a-m+1)2^{m-1}(1-2^{1-\theta(m-1)})$ different endpoints. When both auxiliary factors have a positive real root, every unsigned pattern with constant coefficient one identifies its position in edits about the zero word.

## The information retained through windows of the full degree

Fix a reference word, a start and a competitor at distance $t>0$. For $m\le d$ the competitor has at most one matching pattern for each true edit, since its $m$ powers are independent. Put $k=d-m$. Two estimates for the probability of a match under the uniform true edit are

```math
 \max(2^{-\theta(m-1)},2^{-k}),\qquad 2^{k+1-\min(t,d)/784}.         \tag{4}
```

For the first, consider the polynomial pairs $(U,V)$ satisfying $U(\alpha)=\alpha^t V(\alpha)$. This module over $\mathbf Q[X]$ has basis $(P,0),(J,1)$, where $P$ is the minimal polynomial and $J=X^t\bmod P$. Give each pair the larger degree of its coordinates. If the leading coefficient vectors of the basis pairs are dependent, subtract a scalar monomial multiple of the smaller-degree pair from the other to lower its degree. This terminates, keeps the determinant equal to $P$ up to sign, and gives a basis with independent leading vectors and degrees $r\le s$ summing to $d$. Consequently the rational dimension of the pairs of degree below $m$ is $\max(0,m-r)+\max(0,m-s)$. Indeed no highest coefficient in a polynomial combination cancels.

If both basis pairs have degree below $m$, that dimension is $2m-d$. Projection onto the true edit polynomial is injective because $m\le d$. If its prescribed nonzero constant term is possible, imposing that coefficient removes one dimension. A rational affine space of dimension $u$ contains at most $2^u$ points of a box with two choices per coordinate, by projection on pivot coordinates. Dividing by $2^{m-1}$ gives $2^{-k}$. If just the first pair has degree below $m$, every pair is its polynomial multiple and $2r<d$. A matching pair with nonzero constants gives a reduced ratio, regular and nonzero at zero, of degree at most $r$. The preceding reciprocal argument gives a nonreciprocal factor on each side, hence probability at most $2^{-\theta(m-1)}$. If neither basis pair fits, no match is possible. This proves the first estimate of (4).

For the second estimate, let $D$ represent multiplication by $\alpha$ in the integral power basis. For any signed permutation matrix $S$, set $q=\lceil d/t\rceil$. The known commutator bound gives $`\mathop{\mathrm{rank}}(D^{qt}-S^q)>d/8`$ because $qt\ge d$ and $\alpha$ is nontorsion. Factoring the difference of the powers by a telescoping sum gives $`\mathop{\mathrm{rank}}(D^{qt}-S^q)\le q\mathop{\mathrm{rank}}(D^t-S)`$. In particular that last rank exceeds $\min(t,d)/16$. The two-cube concentration estimate then bounds the number of coincident pairs of **full** $d$-bit readings of the two windows by $2^{d-\min(t,d)/784}$. This bound permits arbitrary signs on the individual positions: reversing the signs translates the ordinary cube, and the concentration bound is uniform in the target. Extend each actual pattern by zeros through length $d$, even if the added sites are beyond the word. Dividing by the $2^{m-1}$ original choices gives (4). [Rank distance for multiplication](../../research/lehmer-mahler-measure/a-strict-collision-bound-for-two-consecutive-power-bases.md#rank-distance-of-a-multiplication-matrix) · [Concentration of two cubes](../../research/lehmer-mahler-measure/rank-distance-and-the-largest-fiber-of-two-binary-cubes.md)

To sum over cuts, let $d^2/(a\ln(2a))\to\infty$ and $d\le a$. For $m=1$ every position is unique by nontorsion. For $2\le m\le 4\log_2(2a)/\theta$, condition (1) holds eventually. Equation (2) permits at most $2(m-1)$ competing starts, and the first proof gives expected number of matches at most $2(m-1)2^{-\theta(m-1)}$. For larger $m$ with $k\ge d/3136$, summing the first estimate of (4) over at most $2a$ competitors gives $o(1)$.

In the remaining range $k<d/3136$, the first estimate of (4) is $2^{-k}$ for all sufficiently large $d$. The distances $0<t<1568(k+1)$ thus contribute $O((k+1)2^{-k})$. For $1568(k+1)\le t<d$, the second estimate gives at most $2^{-t/1568}$ per competing start, again with total $O(2^{-k})$. The longer distances contribute $O(a2^{-d/1568})=o(1)$. There are at most two starts per distance throughout. In particular the expected number of *other* edits with the same endpoint is $O(1)$ at each start. It is $o(1)$ if both $m$ and $d-m$ grow.

For the uniform distribution on all tagged edits, the conditional entropy given the endpoint is the expectation of the logarithm of its fiber size. Jensen's inequality and the preceding expected size bound prove the claimed entropy estimate. The support has at least a constant times $(a-m+1)2^{m-1}$ endpoints, including when $m=d$. Markov's inequality applied separately at each start gives the uniqueness assertion.

## Using the observed delays to retain original sites

Whenever (2) holds, for any positive integers $w,L$ satisfying

```math
          w\le b,\qquad (L-1)b+w\le a,\qquad w+(L-1)v\le d,         \tag{3}
```

one can retain at least $\theta w L$ original positions with distinct binary sums. In each of the $L$ rows starting at $jb$ use the same $\theta w$ or more positions with distinct sums at $\beta_C$ in the first $w$ columns. A signed relation produces row polynomials $E_j$ and, after multiplication by $C(\alpha)^{L-1}$, the polynomial $\sum_{j=0}^{L-1} E_j B^j C^{L-1-j}$. It has degree below $d$ by (3), so its value zero at $\alpha$ makes it identically zero. Evaluating at $\beta_C$ forces $E_{L-1}=0$ because $B(\beta_C)\ne0$ and the chosen columns have distinct sums there. Cancel $C$ and repeat. This proves the claim. [Decoding rows at a pole](decoding-rows-of-powers-through-a-short-rational-function.md#a-grid-of-genuinely-independent-binary-choices)

In the factorial example any positive signed return between disjoint normalized windows of $m$ sites gives a member of $\mathcal T$ under the exact equality lift. Thus $b$ divides every observed delay. For all sufficiently large $d$, (1) holds, $b\ge d-v\ge d/2$, and $(a/b)v\le d/32$. If a single observed delay or the gcd of any nonempty collection is at most $Cd$, take $w=\lfloor d/2\rfloor$ and $L=\lfloor a/b\rfloor$ in (3). This yields at least $(\theta/(2C)-o(1))a$ dissociated positions for fixed $C$. In particular, $s$ distinct positive observed delays imply $b\le(a-m)/s$, giving the same conclusion when $s\ge a/(Cd)$. Conversely, along a factorial sequence with $o(a)$ dissociated positions, either no such delays occur or all of them are multiples of one $b$ with $b/d\to\infty$ along those inputs. If the native unit is nonreciprocal, Smyth and the selection bound already give $\theta a$ original positions. [Factorial degree test and transfer](a-finite-half-rate-threshold-in-factorial-dimension.md)

The edit count applies even when there are no long normalized returns. The number of tagged edits is at most $(a-m+1)2^{m-1}$. Obtaining a positive fraction for the full word in that regime still requires another argument.
