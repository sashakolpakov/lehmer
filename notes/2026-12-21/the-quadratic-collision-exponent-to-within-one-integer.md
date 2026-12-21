# The quadratic collision exponent to within one integer

## A signed bound for all short lengths

At a prime of bit length at least $N$, take a nonzero multiplier $x$ of order at least $N$. Alternatively take $x=T\bmod P$ for a monic integer polynomial $P$ with unit constant coefficient and at least one nontorsion root. With independent fair binary polynomials $f,g$ starting at degree zero put

~~~math
 \begin{aligned}
      U&=\Pr(f(x)=g(x)\text{ at length }N),
      \\ W&=\Pr((T-x)^k\mid f-g\bmod p\text{ at length }kN)
 \end{aligned}
~~~

in the prime model, and use divisibility by $P,P^k$ at the respective lengths in the integer model. Write

~~~math
                   u=-\ln U,\qquad w_k=-\ln W,\qquad t=u/N.
~~~

**Theorem.** For sufficiently small $t$ there is a monic integer polynomial $A$ with unit constant term vanishing at $x$, of degree $a\ge1$, such that for **every** integer $k\ge 50$,

~~~math
       \boxed{\displaystyle
            \frac{w_k}{k^2}\le u-0.03a+C N e^{-c/\sqrt t}.}           \tag{1}
~~~

Here and below $c,C>0$ are absolute and may change. In the integer model $a\ge\deg P$. We assume no upper bound on $N$ in terms of the degree.

For all sufficiently large $k$, including the other values of $t$, this implies

~~~math
    \boxed{\displaystyle
         \frac{w_k}{u}\le k^2+C e^{-c\sqrt k}.}                        \tag{2}
~~~

In particular the first integer $r_k$ giving radius at least one for the [prime average](the-number-of-ordinary-collisions-needed-for-convergence.md#a-series-of-rational-coefficients) satisfies $r_k\le k^2+1$. Under failure of uniform growth the only remaining possibilities at every sufficiently large $k$ are $k^2$ and $k^2+1$. The target for one fixed $k$ is $r_k\le k^2-1$.

## Two thresholds after projection

Write $L=\ln(1/t)$ and use $F_R(j)=f_R(j-\deg R)$ for the log volume of the fitting shifts of a monic polynomial $R$ in width $j$. Let $\Lambda_j$ be the lattice of ordinary integer relations at $x$ in that width. The [early interval estimate (3)](the-collision-bound-with-a-single-logarithm.md#keeping-the-projected-relations) supplies a monic polynomial $Q$ of degree $d$, with unit constant term and $Q(x)=0$, and an integer $m$ with

~~~math
               d\lt m\ll N\sqrt t,\qquad dL\ll u .
~~~

At $m,m+1$ the lattices $T_j$ of fitting shifts of $Q$ minimize $`\ln\det M+\sqrt t(j-\mathrm{rank}\,M)`$ in $\Lambda_j$. In particular the [slice theorem (1)](a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md#the-error-after-normalizing-on-each-interval) applies at $\lambda=\sqrt t$ and any final width $j$ comparable to $N$. The first hypothesis follows by testing the kernels of orthogonal quotients, and the second by padding with zero.

For $m\le j\le N$ write $\Pi_j$ for orthogonal projection off $T_j$ and $J_j=\Pi_j\Lambda_j$. In $J_j$ choose the sublattice $G_v(j)$ of greatest rank minimizing

~~~math
                     \ln\det G+v(d-\mathrm{rank}\,G).
~~~

We use the two thresholds

~~~math
                            v_-=-L/4,\qquad v_+=3 .
~~~

Here are the nesting details for the negative threshold. The minimum exists by discreteness in each exterior power, and a minimizer is primitive in $J_j$. Every rank-$`r`$ orthogonal quotient of a minimizer has determinant at most $e^{vr}$ by comparing with its kernel. Every positive rank-$`r`$ sublattice in the projection of $J_j$ off a greatest-rank minimizer has determinant strictly greater than $e^{vr}$ by lifting and using the tie rule. Thus any injective linear contraction carrying the first lattice of relations into a second carries the minimizing sublattice into the greatest-rank minimizer there at any equal or larger threshold. Otherwise projection off the latter would contract a nonzero orthogonal quotient of the former, contradicting the two inequalities. This gives uniqueness as well.

Padding on either side induces just such a contraction on the projected spaces. The quotient norm can only decrease since each old fitting shift is carried into the new fitting lattice. Injectivity follows since divisibility by $Q$ over the reals is unchanged by either padding, using $Q(0)\ne0$. The projected ranks are therefore nondecreasing. Lifting the minimizing sublattices back to $\Lambda_j$ gives lattices containing $T_j$, nested under either padding and nested in the threshold.

Take the last $j<N$ at which **both** ranks stay constant from $j$ to $j+1$. Such a $j$ exists since the two ranks together increase at most $2d$ times. Write $a,b$ for their respective deficiencies from $d$ at this width and $\ell=a-b\ge0$. Every subsequent step consumes at least one remaining deficiency, so

~~~math
                      N-j\le1+a+b\le1+2d,\qquad j\sim N.              \tag{3}
~~~

The two lifts are saturated in $\mathbb Z^j$. To check this, the log determinant of any lift is $F_Q(j)+\ln\det G$ since the integral kernel of $\Pi_j$ is $T_j$. For a trial use the ordinary minimizer at threshold $\ln\sqrt2$ in $\Lambda_j$. It contains $T_j$ by nesting from $m$, has codimension at most $d$, and log determinant at most $48u$ by [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and monotonicity of collision cost. Thus both lifts have log determinant at most $48u+(3+L/4)d=O(u)$. In the integer model the quotient by $\Lambda_j$ is torsion free. In the prime model the saturation index of either lift divides $p$ by primitivity in $\Lambda_j$, and is smaller than $p$ by its determinant. This proves saturation in both models.

The [consecutive shift argument](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts) now identifies these lifts with the full fitting shifts of polynomials $A,B$ of degrees $a,b$. Indeed the span at $j$ and its shift together add exactly one dimension, by the tie and the last nonzero position. Hence every element of degree less than $j-1$ shifts into the span at $j$. The shifts of its least-degree nonzero element give the span by elimination. Taking primitive generators and using inclusion of $Q$ gives monic unit polynomials with $B\mid A\mid Q$, and saturation gives all fitting integral multiples. They vanish at $x$, so $a\ge b\ge1$.

Optimality at the lower threshold, with the higher minimizer as a trial, gives

~~~math
          F_A(j)-F_B(j)\le \tfrac14 L\ell,\qquad
                            F_A(j),F_B(j)\ll Nt.                      \tag{4}
~~~

The two volumes change by $O(at)$ on replacing $j$ by $N$ since their increments are nonincreasing by orthogonalization and (3) gives $N-j\le3a$.

## The three projected lattices

At width $j$ write $J=J_j$, $G_-=G_{v_-}(j)$, $G_+=G_{v_+}(j)$. Let $K$ be the orthogonal quotient of $G_+$ by $G_-$, and $J'$ the orthogonal quotient of $J$ by $G_+$. Their ranks are $\ell$ and at most $b$, respectively. Set $`\Theta(M)=\sum_{y\in M}e^{-\|y\|^2}`$, and $\kappa=\tfrac12\ln\pi$. Monotonicity of collision cost with length and the slice theorem give

~~~math
    u\ge F_Q(j)+\kappa d-\ln\Theta(J)-O(N e^{-c/\sqrt t}).             \tag{5}
~~~

Summing over cosets and centering by Poisson gives

~~~math
         \Theta(J)\le\Theta(G_-)\Theta(K)\Theta(J').
~~~

For either $M=G_-$ or $M=K$ Poisson gives

~~~math
      \ln\Theta(M)=\kappa\,\mathrm{rank}\,M-\ln\det M+
                    \ln\sum_{\xi\in M^\vee}e^{-\pi^2\|\xi\|^2}.
~~~

A lattice is weakly stable when all sublattices have determinant at least one. The variational bounds above show that $e^{v_-}G_-^\vee$, $e^3 K^\vee$ and $e^{-3}J'$ are weakly stable. For the middle case each orthogonal quotient of $K$ is also one of $G_+$. Apply the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice).

* On $G_-^\vee$ the logarithm of the dual sum is $O(d e^{-c/\sqrt t})$, since $e^{-2v_-}=1/\sqrt t$.
* On $K^\vee$ it is $O(\ell)$.
* On $J'$ the bound is $\ln\Theta(J')\le-b\ln(1-\exp(-e^6/(2\pi e)))<0.001b$.

In particular we keep the actual determinant of $K$ even when its slope is small. Since

~~~math
           \ln\det G_-+\ln\det K=\ln\det G_+=F_B(j)-F_Q(j),
~~~

substitution in (5) and the width adjustment give

~~~math
    u\ge F_B(N)+(\kappa-0.001)b
           -O\left(\ell+at+N e^{-c/\sqrt t}\right).                  \tag{6}
~~~

## Using both polynomials at the long length

Put $i=\lfloor k/4\rfloor$, $\theta=i/k$, so $1/5\le\theta\le1/4$. Use

~~~math
                S=A^iB^{k-i},\qquad \bar d=b+\theta\ell .
~~~

This vanishes to the required order in the prime model, and $P^k\mid S$ in the integer model. The [collision upper bound (1)](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) on the fitting shifts of $S$ gives $w_k\le F_S(kN)+k\bar d\ln2$.

Apply the [mixed determinant bound (1)](a-saving-for-products-of-two-different-recurrences.md#a-determinant-bound-at-the-same-total-width). Its small volume and degree hypotheses hold by (4) and $a\le d\ll Nt/L$. Thus

~~~math
 \begin{aligned}
   \frac{w_k}{k^2}
   &\le F_B(N)+\theta(F_A(N)-F_B(N))
        +\left(\tfrac12+\frac{\ln2}{k}\right)\bar d
        -\frac{\theta(1-\theta)}2\ell(L-O(1))
   \\ &\le F_B(N)+\left(\tfrac12+\frac{\ln2}{k}\right)b
                    -\frac{L\ell}{40}+O(\ell+at).
 \end{aligned}                                                        \tag{7}
~~~

Indeed (4) charges at most $\theta L\ell/4+O(at)$, while $(1-\theta)/2-1/4\ge1/8$. The coefficient $\kappa-0.001-1/2-(\ln2)/50$ is greater than $0.05$. Comparing (6) and (7), taking $t$ sufficiently small and using $a=b+\ell$ proves (1). In fact a negative term of size $L\ell$ remains if the recurrences differ.

## What the series still requires

If $t>1/k$, identical words give $w_k\le kN\ln2<k^2 u$. Otherwise (1) applies for large $k$, and

~~~math
            k^2 t^{-1} e^{-c/\sqrt t}\ll e^{-c'/\sqrt t}
                                          \le e^{-c'\sqrt k}.
~~~

This proves (2).

For real $r>0$ let $F_{k,r}$ be the power series whose coefficient of $z^N$ is the average over $kN$-bit primes of the sum of $U^r/W$ over $\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2$. For large $k$, $r=k^2+1$ gives absolute convergence of every derivative at one. Indeed when $t>2/k$, even summing over all $2^{kN}$ possible multipliers costs at most $\exp(-(2-2\ln2)kN)$. When $t\le2/k$, (2) bounds each summand by $\exp(-u/2)$. Group these inputs by $s/2<t\le s$ starting at $2/k$ and halving. The [count of slow multipliers (1)](../2026-12-18/counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md) bounds the sum per group at a prime by

~~~math
      \exp\left(C kN s^{9/4}(\ln(1/s))^{1/4}-Ns/4\right)
                                                        \le e^{-Ns/8}
~~~

for large $k$. Indeed the ordinary collision at length $kN$ has probability at least $U^k$, so the peak there is at least $e^{-kNs}$. For fixed $k$ the [short word lower bound](the-number-of-ordinary-collisions-needed-for-convergence.md#the-upper-estimate-for-the-sum) gives $t\gg(\ln\ln N/\ln N)^3$ at large $N$, so there are $O(\ln\ln N)$ nonempty groups and their combined contribution decays faster than every power of $N$.

The [exact rate formula (6)](recovering-the-collision-radius-at-the-full-prime-width.md#an-ordinary-average-over-all-the-primes-and-multipliers) and the [repetition argument](the-number-of-ordinary-collisions-needed-for-convergence.md#why-one-fewer-collision-would-suffice) show that at any fixed large $k$ a single integer table with $w_k>r u$ rules out radius at least one at that integer $r\ge2k$. Under failure, $r_k\ge k^2$ for every $k$. Combining these facts with (2) gives the two possibilities stated above.

The signed part gives more information. For any violation of $w_k\le k^2 u$ one must have $N/a\gg\exp(c/\sqrt t)$, hence $N/a\gg\exp(c\sqrt k)$. For a violation of $w_k\le(k^2-1)u$, identical words again require $t\le1/k$ for large $k$. By (1),

~~~math
                 0.03a< Nt/k^2+C N e^{-c/\sqrt t}.
~~~

Thus $N/a\gg k^2/t\ge k^3$ is necessary. The exponential restriction at the exact square need not hold one integer below it. The interval of lengths beyond these bounds remains open.
