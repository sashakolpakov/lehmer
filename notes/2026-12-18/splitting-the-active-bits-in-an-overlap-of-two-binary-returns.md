# Splitting the active bits in an overlap of two binary returns

For a finitely supported random variable $Z$ in an abelian group let $q(Z)=\Pr(Z=Z')$ for an independent copy. Take independent $X,D,Y$, where $D$ is a fair binary subset sum on $k$ consecutive iterates of a group element under an automorphism. This includes powers of any nonzero element of a finite field and powers of any algebraic unit.

**Overlap bound.** With $\gamma=1/20000$ we have
~~~math
          q(X+D)q(D+Y)\le 2q(D)^\gamma q(X+D+Y).                       \tag{1}
~~~
The saving is a fixed fraction of the entire collision entropy of the overlap. No upper bound on the number of binary representations of any output is needed. In particular the saving can grow with the overlap length even for a fixed algebraic unit of fixed degree.

## Assign each difference to one side

Write $D-D'=\sum_i\eta_i z_i$, where $z_i$ are the steps and each independent $\eta_i$ takes $0,1,-1$ with probabilities $1/2,1/4,1/4$. For each site toss another independent fair coin assigning its difference to the left or the right. Let $L,R$ be the resulting two sums. Then
~~~math
 \begin{aligned}
 q(X+D)q(D+Y)
  &\le\Pr(X-X'+L=0,\ Y-Y'+R=0)
  \\ &\le\mathbb E\left[{\bf1}_{E}\,p_A\right],
 \\ E&=\{X-X'+D-D'+Y-Y'=0\},\qquad A=\{i:\eta_i\ne0\}.
 \end{aligned}                                                        \tag{2}
~~~
Here $p_A$ is the peak probability of an ordinary fair subset sum on $A$. Both inequalities hold for arbitrary steps.

For the first inequality integrate on two copies of the character group of the finitely generated subgroup containing the supports. At site angles $u,v$ the factor for independent differences in the two sums is $\cos^2(u/2)\cos^2(v/2)$. Assigning a single difference by a coin replaces this by
~~~math
                 \tfrac12\big(\cos^2(u/2)+\cos^2(v/2)\big).
~~~
This is at least the product. All factors including those for the differences of $X,Y$ are nonnegative. Orthogonality proves the inequality. For the second inequality condition on both outside differences and every $\eta_i$. The two equations require $E$. Given $E$, it suffices that $L$ hit a specified value. Its distribution is a translate of an ordinary fair subset sum on $A$, by complementing the bits with negative sign. This proves (2).

## Dense and sparse sets of active sites

Put $s=-\ln q(D)$ and assume $k>0$. For any $A$,
~~~math
                 -\ln p_A\ge\frac{|A|}{192k}\,s .                      \tag{3}
~~~
To prove it let $H(I)$ denote Shannon entropy in nats of the sum on $I$. It is increasing and submodular. Indeed adding an independent step increases entropy by the mutual information of that step with the new sum. Adding other independent steps to the sum decreases that information by data processing. Translate $A$ by each integer from $1-k$ to $k-1$ and intersect with the original interval. Every point belongs to exactly $|A|$ of these sets. By submodularity their entropies sum to at least $|A| H([0,k))$, as seen by adding sites in increasing order and comparing each increment to the one after all previous sites. Each entropy is at most $H(A)$ by monotonicity and the automorphism. Thus $(2k-1)H(A)\ge |A|s$ since Shannon entropy dominates collision entropy. The [binary peak inequality (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $96(-\ln p_A)\ge H(A)$, proving (3).

Assume first $s\le0.60k$. For $|A|\ge k/100$, (3) gives $p_A\le e^{-\gamma s}$. For every fixed realization of the $\eta_i$, the probability of $E$ over the remaining differences is at most $q(X+Y)$ by Cauchy–Schwarz. Also $q(X+D+Y)\ge q(X+Y)q(D)$ by independent returns. Consequently
~~~math
   \Pr(|A|\lt k/100\mid E)
       \le e^s \Pr(\mathop{\mathrm{Bin}}(k,1/2)\lt k/100)
       \le e^{s-0.63k}\le e^{-\gamma s}.
~~~
The binomial bound follows from $\ln 2-h(1/100)>0.63$ with $h(t)=-t\ln t-(1-t)\ln(1-t)$. Now (2) proves (1).

If $s>0.60k$, let $K$ be the largest number of masks giving one output of $D$. Then $K\le2^k\sqrt{q(D)}$. The [mask overlap inequality (5)](an-early-return-in-one-pair-of-ordinary-binary-words.md#overlap-for-collision-probabilities) gives
~~~math
  \frac{q(X+D)q(D+Y)}{q(X+D+Y)}
       \le K(2/3)^k
       \le e^{k\ln(4/3)-s/2}\le e^{-\gamma s}.
~~~
This settles the other case. The empty overlap is immediate.

## Excess over the limiting collision rate

On consecutive powers of any algebraic unit write $s_m=-\ln q_m$ for the negative log collision probability and $b=\lim s_m/m=\inf s_m/m$. Iterating (1) with $k$ shared sites and length $m$ gives
~~~math
     q_{k+r(m-k)}\ge q_m^r(2q_k^\gamma)^{1-r}\qquad(1\le k\lt m).
~~~
Letting $r\to\infty$ gives
~~~math
       s_m-mb\ge \max_{1\le k\lt m}\{\gamma s_k-kb\}-\ln 2 .              \tag{4}
~~~
The argument also works in a prime cycle, though the infinite-time rate there is zero.

Suppose the unit is nontorsion of degree $d$. Define $f(a)=a^{-1/3}\ln(1/a)$ for $0<a<1$. At small rates (4) implies
~~~math
             s_m\le ma\quad\Longrightarrow\quad
                  s_m-mb\gg d f(a)                                    \tag{5}
~~~
for all sufficiently small $a>0$, with absolute constants. Indeed apply the [degree-uniform fourth-root estimate (11)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) with parameter $a/\gamma$. The negative log peak at $m$ is at most $s_m$. Thus for some $k\le m$,
~~~math
             s_k-2ka/\gamma\gg d(a/\gamma)^{-1/3}\ln(\gamma/a).
~~~
This forces $k<m$. Use $b\le a$ in (4) and absorb the constant term. In fact $s_k\le s_m$ by monotonicity of the collision cost, giving $k<\gamma m/2$ directly. The gain in (5) is over the full term $mb$, and its coefficient per degree diverges as $a\to0$.

## A carry bound retaining the discriminant

Let $Q$ be the minimal polynomial of the nontorsion unit, put $H=\ln M(Q)$ and set
~~~math
       \rho(Q)=\frac{d\ln d-\ln|\mathop{\mathrm{disc}}(Q)|}{2d}+H.
~~~
This is nonnegative by the Vandermonde bound $`|\mathop{\mathrm{disc}}(Q)|\le d^d e^{2(d-1)H}`$. For all $i,j\ge1$, $m=i+j$,
~~~math
       s_i+s_j-s_m\le \ln\binom{m+d}{d}+d\ln2+d\rho(Q).                     \tag{6}
~~~
Here $s_i,s_j,s_m$ refer to this one polynomial. To see this, let $X,Y$ be the two independent signed blocks of lengths $i,j$ with starting exponent zero. A collision requires $X+\alpha^i Y=0$. For each possible carry $Y$ in such a collision the probability of the specified two values is at most $q_i q_j$ by Cauchy–Schwarz.

Embed the lattice $\mathbb Z[\alpha]$ by the values at the roots $z$ of $Q$, using a real space of dimension $d$ with conjugate coordinates paired. The carry lies in the sum of $m$ centered segments with parameters in $[-1,1]$. On the coordinates $|z|\le1$ take the $j$ columns with entries $z^l$ for $0\le l<j$, zero on all other coordinates. On the coordinates $|z|>1$ take the $i$ columns with entries $-z^{-l}$ for $1\le l\le i$, zero elsewhere. This uses $Y$ on the first group and $-\alpha^{-i}X$ on the second.

Add the fundamental parallelepiped of the first $d$ powers to this zonotope. Its volume divided by the fundamental volume bounds the number of carries, by disjoint translates up to boundaries. The volume is a sum of absolute determinants of $d$ columns among the $m+d$ segment vectors, using full segment lengths. This is the [zonotope volume formula](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube). For the volume ratios we may take determinants directly in the complex embedding coordinates, since the change from real coordinates contributes the same factor in numerator and denominator. The denominator is $`|\mathop{\mathrm{disc}}(Q)|^{1/2}`$. At a root $z$ every numerator row has norm at most $2\sqrt d\max(1,|z|)^{d-1}$. Thus the count is at most
~~~math
           \binom{m+d}{d}\, 2^d\exp(d\rho(Q)).
~~~
This proves (6).

## A dyadic comparison using only ordinary binary collisions

For $N=2^j$ put
~~~math
     a_j=\min_{Q,\ 1\le m\le N}\frac{s_m(Q)}m ,
~~~
using minimal polynomials of all nontorsion units. At a minimizing pair we can require $N/2<m\le N$, since doubling a shorter length never increases the ratio. Denote any such choice by $(Q_j,m_j)$, put $d_j=\deg Q_j$ and $x_j=d_j/2^j$.

These are finite data for large $j$. The degree-ten benchmark gives $a_j<0.17$ eventually by convergence at that polynomial. A minimizer must have a nontrivial collision, so it suffices to use the finitely many nontorsion factors of nonzero signed polynomials fitting in length $N$. Alternatively minimize the collision cost per site in the interval of lengths $(N/2,N]$ over primes $2^{N^2-1}<p<2^{N^2}$ and multipliers of order at least $N^2$. This gives the same value by the [equality of binary partitions in the large prime experiment](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#a-finite-experiment). Indeed all eligible factors have $d<N$ and $M(Q)\le\sqrt N$ by Jensen and Parseval, so the log discriminant bound is $O(N\ln N)$. At a native minimizer $H<0.23$ by the [Gaussian estimate (4)](the-exponential-rate-of-one-binary-return-and-its-reversal.md#estimates-at-one-divisor), since $b(Q)\le a_j$. Therefore the [prime ideal estimate (17)](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) gives a reducing root of order at least $N^2$ for every native minimizer. Conversely a nonzero modular collision has a factor vanishing at the multiplier, necessarily nontorsion since any possible torsion order $r\ge N^2$ has $\varphi(r)>N$ eventually. For instance $\varphi(r)\ge r/(1+\log_2 r)$. Every nonzero native signed value has absolute norm at most $N^d(\sqrt N)^N<p$. Thus the partition of all binary words at the given width is preserved by reduction.

The sequence $a_j$ decreases to $`b_*`$ by taking the infimum in the two variables. For absolute $c,C>0$ and every sufficiently large $j$ we have
~~~math
 \boxed{\displaystyle
   c x_j f(a_j)
     \le a_j-a_{j+1}
     \le C x_{j+1}\left(\ln(2/x_{j+1})+\rho(Q_{j+1})\right).}          \tag{7}
~~~
In particular $\sum_j x_j f(a_j)<\infty$ unconditionally.

For the lower bound use $(Q_j,m_j)$ and write $m=m_j$, $a=a_j$. Two words of length $m$ with $k<m$ common sites give by (1)
~~~math
 (2m-k)(a-a_{j+1})\ge\gamma s_k-ka-\ln2 .
~~~
Indeed $2m-k$ is an admissible length at stage $j+1$. For sufficiently small $a$ the choice of $k$ in (5) makes the right side at least a constant times $d_j f(a)$. For $a$ bounded away from zero use $k=d_j$ and the mask overlap inequality with multiplicity one. The right side can then be replaced by $d_j(\ln(3/2)-a)$, sufficient since $a<0.17$ and $f(a)$ is bounded on this range.

For the upper bound take $m=m_{j+1}$ and split it into lengths $\lfloor m/2\rfloor,\lceil m/2\rceil$. Both are at most $2^j$, so the sum of their costs at $Q_{j+1}$ is at least $ma_j$. Apply (6) and use $\binom{m+d}d\le(e(m+d)/d)^d$ and $m>2^j$. This proves (7).

## The remaining upper estimate

Define
~~~math
             T_j=x_j\left(\rho(Q_j)+\ln(2/x_j)\right).
~~~
By (7) the positive series $\sum_j T_j z^j$ bounds the drops from above up to a shift and an absolute factor. A sufficient condition for the gap is
~~~math
                 \sum_{j\le J} j^3 T_j=o((\ln J)^4),                   \tag{8}
~~~
starting at any sufficiently large fixed index. Indeed in the absence of a gap we would have $a_k\ll\sum_{j>k}T_j$. But $a_k\gg(\ln k/k)^3$ by the [bounded-degree rate estimate (5)](the-exponential-rate-of-one-binary-return-and-its-reversal.md#estimates-at-one-divisor). Summing with weights $k^2$ and writing $V(J)$ for the sum in (8) would give
~~~math
    (\ln J)^4\ll V(J)+\sum_{h\ge0}2^{-3h}V(2^{h+1}J),
~~~
impossible under (8). For example $x_j(\rho(Q_j)+\ln j)=O((\ln j)^2/j^4)$ suffices, by separating $x_j<j^{-6}$ for the logarithmic term.

There is also a restriction on how small the discriminant loss could be. For **every** nontorsion unit with $H$ sufficiently small one has
~~~math
                        \rho(Q)\gg f(H).                               \tag{9}
~~~
In fact iterate (6) at equal halves starting at width $m\ge d$. Divide the inequality at width $2^{l+1}m$ by $2^{l+1}$ and sum for $l\ge0$. The left side telescopes, and $\sum_{l\ge0}(l+1)2^{-l-1}=2$, giving
~~~math
              s_m-mb\le d\big(\rho(Q)+\ln(m/d)+O(1)\big).
~~~
If $\rho(Q)>f(H)$ there is nothing to prove. Otherwise take $m=\lceil 4d f(H)/H\rceil$. Since $\ln(m/d)=O(\ln(1/H))=o(f(H))$ and $b\le H$, this gives $s_m/m\le2H$. By (5), $s_m-mb\gg d f(2H)$. Combining gives (9).

The lower bound in (7) now has a coefficient per degree that grows without bound on any hypothetical sequence with $a_j\to0$. It still permits a divergent total relative drop. The upper estimate (8) and a uniform positive rate remain open.
