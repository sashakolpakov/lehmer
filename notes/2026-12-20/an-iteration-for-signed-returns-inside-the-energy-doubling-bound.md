# An iteration for signed returns inside the energy doubling bound

Write $S$ for the natural log of the number of distinct binary sums of a list of $n$ elements of an odd prime cycle. Write $B$ for the negative log probability that two independent fair binary words have both the same size and the same reading. All results here also apply in torsion-free abelian groups. In the Fourier argument one can use just the finitely generated subgroup spanned by the list.

For a subset $V$ of positions let $T(V)$ count its signings of sum zero with equally many signs of each kind. A successful set is one with $T(V)>0$. With $g_l$ the number of successful $l$-sets, put

~~~math
     F(x)=\sum_V T(V)x^{|V|},\qquad
     G(x)=\sum_l g_l x^l,\qquad
     Z(x)=\sum_l E_l x^{2l},
~~~

where $E_l$ counts ordered equalities $\mathbf1_A+\mathbf1_B=\mathbf1_C+\mathbf1_D$ between successful $l$-sets in $\mathbb Z^n$. Each polynomial includes its constant term one. We use positive integer $j$ and $r=j/n$ in the limit $j\to\infty$, $r\to0$.

## A bound for all lists

For every fixed positive integer $h$ put

~~~math
      A_h=2(1-2^{-h})2^{-h/(2^h-1)},\qquad B_0=\min(S,B).
~~~

**Theorem.** Uniformly over the list,

~~~math
 \boxed{\displaystyle
   \ln Z(r)\ge \frac8h(A_h j-B_0)-O_h(jr+\ln(1+j)).}                  \tag{1}
~~~

Consequently the [doubling bound](a-circle-of-zeros-from-two-values-of-the-energy-polynomial.md#two-tests-in-the-prime-cycle) holds eventually throughout

~~~math
             \boxed{j\ge(4/5) B_0
                      \quad\Longrightarrow\quad
                         Z(2r)\le1024^j Z(r).}                      \tag{2}
~~~

Using (1) directly gives $j\ge(47/50)B_0$ by taking $h=5$, $A_5>1.7325$ and $\ln Z(2r)\le8j$. For (2) we also use convexity twice in [the argument below](#a-smaller-upper-threshold).

This improves the [earlier range](one-integer-radius-and-bounds-on-both-sides-of-the-doubling-test.md#a-bound-at-every-prime-above-a-threshold) $j\ge(7/5) B_0$. Smaller $j$ are still needed.

## A comparison of three polynomials

We first show that, for any fixed $u>0$,

~~~math
               \ln G(ur)\le\frac14\big(\ln Z(r)+u^2j\big)
                                      +O_u(jr+\ln(1+j)).            \tag{3}
~~~

There are at most $D_l=\binom{n+2l-1}{2l}$ possible sums of two indicators, so $g_l^4\le D_l E_l$. As in the earlier range, two applications of Hölder give

~~~math
  G(ur)^4
    \le Z(r)\left(\sum_{l=0}^n[D_l(u^2r)^{2l}]^{1/3}\right)^3
    \le Z(r)(1-e^{-1/(2j)})^{-2}(1-u^2r e^{1/(2j)})^{-n}.
~~~

The second inequality inserts $e^{l/j}$ inside the cube root and uses the full binomial series. This proves (3).

The [signing identity (4)](the-number-of-splits-of-a-union-at-the-rarest-even-size.md#a-finite-identity-and-the-upper-bounds) gives

~~~math
      T(V)^2=\sum_{A\subseteq V}T(A)T(V\setminus A),\qquad
        \sum_V T(V)^2 y^{|V|}\le F(y)^2 .
~~~

The equality uses injectivity of doubling to recover the two signed returns on the agreement and disagreement sets. The inequality drops disjointness. By Cauchy–Schwarz over successful sets, for any $x,y>0$,

~~~math
                          F(x)^2\le G(x^2/y)F(y)^2.                  \tag{4}
~~~

In particular if $a,b>0$ are fixed, with $f(a)=\ln F(ar)$ we get

~~~math
          f(a)-f(b)\le\frac{\ln Z(r)}8+\frac{a^4}{8b^2}j
                                      +O_{a,b}(jr+\ln(1+j)).        \tag{5}
~~~

At the endpoints we have

~~~math
           2aj-B_0-O_a(jr+\ln(1+j))\le f(a)\le2aj .                 \tag{6}
~~~

Indeed at $z=ar$ sufficiently small, use two independent words with bit probability $q\le1/2$ satisfying $2q(1-q)=2z/(1+2z)$. The probability of agreement in size and sum is exactly $F(z)/(1+2z)^n$, by the probabilities of the three differences at one site. It is at least $e^{-B}$ since all Fourier factors $1-2q(1-q)(1-\cos\theta_i)$ are nonnegative and minimized at $q=1/2$. Each word has expected size at most $2aj$, so by Markov and Cauchy–Schwarz this probability is also at least $e^{-S}/(4(1+4aj))$. The upper bound drops all constraints.

## The radii in the iteration

Use (5) on $h$ successive pairs $a_i,a_{i-1}$ and (6) at the endpoints. This gives (1) with $A_h$ replaced by

~~~math
               2(a_h-a_0)-\sum_{i=1}^h\frac{a_i^4}{8a_{i-1}^2}.
~~~

Let $y=2^{h/(2^h-1)}$, take $a_h=2/y$ and determine the remaining radii backwards by

~~~math
     R_i=\frac{a_i^2}{a_{i-1}^2}=2y^{2^{h-i}}\qquad(1\le i\le h).
~~~

The product of these ratios is $2^{2h}$, so $a_0=2^{-h}a_h$. As $R_{i+1}^2=2R_i$, the terms $a_i^4/(8a_{i-1}^2)$ double at each step. The last is $a_h/2$. Thus their sum is $a_h-a_0$, giving the displayed $A_h$.

This choice maximizes the expression for these endpoint estimates. To see it, fix $a_0,a_h$ and use $t_i=a_i^2$. The sum of $t_i^2/(8t_{i-1})$ is convex in the intermediate $t_i$, and its stationary equations are $R_{i+1}^2=2R_i$. They give the same formula with $y=((a_h/a_0)^2/2^h)^{1/(2^h-1)}$. At fixed ratio $D=a_h/a_0>1$ the cost is $a_h^2 y(1-2^{-h})/2$. Maximizing first over $a_h$ leaves $2(1-1/D)^2/(y(1-2^{-h}))$, whose log derivative in $\ln D$ is $2/(D-1)-2/(2^h-1)$. The maximum occurs at $D=2^h$, as claimed. Ratios at most one give no positive gain.

## A smaller upper threshold

For each fixed $a>0$ and $0<x<1$,

~~~math
                    f(xa)\le xf(a)+O_a(jr).
~~~

Indeed $F(ar)$ is the integral of $\prod_i (1+2ar\cos\theta_i)$ on the dual including the balance variable. The factors are positive for large inputs. Replacing each factor at $xar$ by the $x$-th power of the factor at $ar$ costs $O_a(r^2)$ in its log by Taylor's theorem. Now use concavity of the power $x$ on the positive real axis.

Let $W=\ln Z(r)/j$. Apply the radii above with $a_h=a$, $a_0=xa$ and $y=(2^hx^2)^{-1/(2^h-1)}$. From (5) and the new initial bound,

~~~math
       (1-x)f(a)/j\le \frac{hW}8+
              \frac{a^2}2(1-2^{-h})y+o(1).                          \tag{7}
~~~

For the other use of convexity suppose $\log_2(Z(2r)/Z(r))\ge dj$ for some fixed $d\ge8$. Since $\ln Z(e^s)$ is convex, for every $u\ge2$,

~~~math
          W+d\ln u\le\frac{\ln Z(ur)}j\le 4u,\qquad
                        W\le d(1-\ln(d/4)).                        \tag{8}
~~~

Take $u=d/4$ in the last step.

With $d=10$, $h=5$, $x=1/20$ and $a=9/5$, define the sparse collision cost $C(z)=n\ln(1+2z)-\ln F(z)$. By (6)–(8),

~~~math
   \frac{B_0}j+o(1)\ge \frac{C(9r/5)}j
      \ge\frac{18}5-\frac{20}{19}
           \left(\frac{50}8(1-\ln(5/2))
              +\frac{81}{50}\frac{31}{32}(25/2)^{1/31}\right)+o(1)
      >1.257+o(1).                                                  \tag{9}
~~~

For the strict numerical margin use $(25/2)^{1/31}<1.08489$ by raising to the power $31$ and $\ln(5/2)>0.91629$ from twice the first eight terms of the inverse hyperbolic tangent series at $3/7$. Thus $j\ge(4/5)B_0$ rules out the assumed ratio eventually, proving (2). The same proof only needs $C(9r/5)\le (5/4)j$.
