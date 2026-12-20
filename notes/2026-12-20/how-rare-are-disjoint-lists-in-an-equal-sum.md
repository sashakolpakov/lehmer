# How rare are disjoint lists in an equal sum?

## A test on the entire sparse range

Let $p$ be an $n$-bit prime, let $x$ have order at least $n$ and set $m=\lfloor n/2\rfloor$. Sample uniformly from the pairs of ordered lists of $h$ indices in $[0,m)$ for which the sums of the corresponding powers of $x$ agree. Allow repetitions on both sides. Write $L$ for the number of distinct indices common to the two lists.

**Theorem.** Uniform exponential growth of ordinary binary sums is equivalent to the following bound. There are absolute $c,\delta>0$ such that for all sufficiently large eligible inputs,

~~~math
            \boxed{\displaystyle
              \Pr(L=0)\le e^{-ch}\qquad(1\le h\le\delta m).}           \tag{1}
~~~

In fact the same equivalence holds with $\Pr(L\le ch)$ on the left, possibly decreasing $c,\delta$. The earlier [mean and upper tail tests](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#two-finite-tests) asked for some pairs with many shared indices. Here it suffices to bound the proportion with **no** common index. Equivalently, compare the number of equal sums after forbidding just the $m$ opposite pairs $(i,i)$ with the count before doing so. This test includes all sparse lengths and does not require finding any threshold first.

If uniform growth fails, on the [sequence with least expected overlap](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#the-extremum-and-the-distribution-forced-by-failure) take any $h\sim S/4$, with $S$ the log number of ordinary sums on the full $n$ sites. Here $\mu=h^2/m\to\infty$ and $\mu/h\to0$. We have, for $0\le a<1$ fixed,

~~~math
        \boxed{\displaystyle
           \ln\Pr(L\le a\mu)
                  =-\mu(1-a+a\ln a)+o(\mu).}                         \tag{2}
~~~

In particular the log fraction at $L=0$ is $-(1+o(1))h^2/m$, violating (1). We use $0\ln0=0$.

## A finite lower tail bound for an arbitrary list

Allow any $m$ elements $g_i$ in a finite abelian group, with the same sampling experiment. Let $A_h$ count the returning pairs, $A_0=1$, $B_j=A_j/A_{j-1}$, and put $b_h=h^2m/B_{2h}$. There are absolute $c_0,\delta_0>0$ such that

~~~math
     \boxed{\displaystyle
            \Pr(L\le c_0 b_h)\le 3e^{-c_0 b_h}
                    \qquad(1\le h\le\delta_0 m).}                     \tag{3}
~~~

The scale depends only on two adjacent return counts. For the proof choose a uniform character $\chi$ and an independent uniform angle $\phi$. Put $z_i=e^{\mathrm i\phi}\chi(g_i)$, $X=m^{-1}\sum_i\Re z_i$ and $V=|X|$. For $0\le u\le1$ define

~~~math
          P_u(t)=\prod_{i\lt m}\left[
             e^{t(z_i+\bar z_i)}
                    -u(e^{tz_i}-1)(e^{t\bar z_i}-1)\right].
~~~

Then with $0^0=1$,

~~~math
   \mathbb E_{\rm return}(1-u)^L
     =\frac{\mathbb E [t^{2h}]P_u(t)}{A_h/(h!)^2},
     \qquad
     \frac{A_h}{(h!)^2}
       =\frac{(2m)^{2h}}{(2h)!}\mathbb E V^{2h}.                       \tag{4}
~~~

Indeed integrating the angle balances the lengths, and the character imposes the equality of sums. At any site used on both sides the factor changes its coefficient by the multiplier $1-u$. This accounts for any multiplicities at that site.

### Coefficients away from a small mean

Reverse all $z_i$ if necessary to make $X=V$. This preserves every even coefficient. Write $\ln P_u(t)=\sum_{r\ge1}c_rt^r$ at zero. For an absolute $C$,

~~~math
             c_1=2mV,\qquad c_2=-um,\qquad
             |c_r|\le um C^r\quad(r\ge3).                             \tag{5}
~~~

Indeed after the linear term the logarithm is a sum of
$\ln(1-u(1-e^{-tz_i})(1-e^{-t\bar z_i}))$. On a sufficiently small fixed circle its absolute value per site is $O(u)$, giving (5) by the coefficient formula.

For $V>0$ put $R=h/(mV)$ and $Q=uh/(mV^2)$. If $R+Q$ is sufficiently small, the coefficients through degree $2h$ are positive and

~~~math
     \ln\frac{[t^{2h}]P_u(t)}{(2mV)^{2h}/(2h)!}
           =-\frac{u h(2h-1)}{2mV^2}
                        \big(1+O(R+Q)\big).                           \tag{6}
~~~

Here and below the constants in coefficient bounds are absolute. To prove this write $a_j=[t^j]P_u$ and $D_j=j a_j/(2mV a_{j-1})$. Logarithmic differentiation gives

~~~math
        D_j=1+\sum_{r=2}^j\frac{r c_r}{(2mV)^r}
             \prod_{s=1}^{r-1}\frac{j-s}{D_{j-s}} .                   \tag{7}
~~~

Starting with $D_1=1$, if preceding ratios are at least $1/2$, the terms $r\ge3$ are bounded in absolute sum by $O(uj R/(mV^2))$, by a geometric series. The term for $r=2$ is $-u(j-1)/(2mV^2 D_{j-1})$. Thus all $D_j=1+O(Q)$ by induction. Substitution in (7), taking logarithms and summing proves (6).

### Averaging the coefficient

We record two general bounds. The [multiplicity-vector argument](two-colours-for-an-equal-sum-and-doubling-the-interval.md#counting-the-colourings) gives $A_h\ge(mh/(2e))^h$ for $h\le m$. Also the ratios $B_i$ increase weakly. In particular $b_h\le 2eh$. Under the law with density $V^{2h}/\mathbb E V^{2h}$ the event $V^2>4B_{2h}/m^2$ has probability at most $4^{-h}$. Indeed
$\mathbb E V^{4h}/\mathbb E V^{2h}\le A_{2h}/(m^{2h}A_h)\le(B_{2h}/m^2)^h$ by (4), since the central binomial factor $\binom{2h}h/4^h$ decreases with $h$.

Take a large fixed $K$, a small fixed $v>0$, then a sufficiently small fixed $u>0$ and finally $\delta_0>0$ sufficiently small. On $V<v\sqrt{h/m}$ use the circle of radius $K\sqrt{h/m}$. By (5),

~~~math
        |[t^{2h}]P_u|
          \le (m/(K^2h))^h\exp((2Kv+C' uK^2)h).
~~~

Choose the constants in the order above to make this at most $e^{-2h} A_h/(h!)^2$, using $h!\le h^h$. On the remaining region $R+Q\le \sqrt{\delta_0}/v+u/v^2$ is small enough for (6) with relative error at most $1/2$. Here the coefficient is at most the unmodified one, and on $V^2\le4B_{2h}/m^2$ its ratio is at most $e^{-u b_h/16}$. Consequently

~~~math
             \mathbb E_{\rm return}(1-u)^L
                   \le e^{-u b_h/16}+4^{-h}+e^{-2h}.
~~~

Apply Markov's inequality, using $b_h\le2eh$ and decreasing $c_0$ if necessary, to obtain (3).

## Recovering the mass at zero

Return to the sequence of (2). At $h\sim S/4$ the [walk limits (4)](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#finding-the-minimizing-length) give $M_h=A_h/m^{2h}=\exp(-2h+o(h))$ and $B_{h+1}/m^2\to1$. Thus $V\to1$ in probability under the $V^{2h}$ weight. Indeed the mean of $V^2$ there is $(2h+1)B_{h+1}/((2h+2)m^2)$.

Now take **any** fixed $0<u\le1$. On $V<v$ for a small fixed $v$ use radius $Kh/m$ with a large fixed $K$. By (5) the coefficient has absolute value at most

~~~math
              (m/(Kh))^{2h}\exp(2Kvh+O(K^2h^2/m)).
~~~

This is at most $e^{-h}A_h/(h!)^2$ for large enough $K$ then small enough $v$, by the estimate on $M_h$. Everywhere else (6) gives a positive coefficient with ratio $\exp(-u\mu(1+o(1))/V^2)$. Bound it above using $V\le1$, and below on $V\ge1-o(1)$ of probability tending to one. The small-mean error is negligible even in the lower bound since $\mu=o(h)$. Therefore

~~~math
                  \ln\mathbb E_{\rm return}(1-u)^L
                            =-u\mu+o(\mu).                            \tag{8}
~~~

The substitution $u=1$ proves (2) at zero. For $0<a<1$ apply Markov at $1-u=a$ for the upper bound. For $0<b<a$ change law by the factor $b^L$ and normalize. By (8) the log moment generating function divided by $\mu$ then tends to $b(e^t-1)$ near $t=0$. The derivative at zero is $b$, so the two exponential Markov bounds give concentration of $L/\mu$ in any fixed neighbourhood of $b$. On $b-\epsilon<L/\mu<b+\epsilon<a$ undo the tilt, obtaining a lower log rate at least $b-1-(b-\epsilon)\ln b$. Send $\epsilon$ to zero and then $b$ up to $a$ to prove (2).

## Proof of the equivalence

Under uniform growth, the [translated dissociated set estimate](two-colours-for-an-equal-sum-and-doubling-the-interval.md#how-many-distinct-indices-coincide) gives $B_{2h}\le Cmh$ for $2h\le m$. Consequently $b_h\ge h/C$ and (3) proves the stronger version of (1) for all sufficiently large $h$. For bounded lengths the same ratio estimate gives $A_h\le(Cmh)^h$. At least $(m)_h h!$ pairs have $L=h$ by using $h$ distinct sites and permuting the second list. Their proportion has a fixed positive lower bound over the finitely many remaining lengths. Decreasing $c$ accounts for them. Conversely (2) contradicts (1) if uniform growth fails.

Thus the desired exponential bound concerns one simple exclusion. The unconditional estimate (3) loses strength when $B_{2h}$ is much larger than $mh$. That is the regime which would have to be excluded or controlled by a separate argument.
