# Overlap and entropy lower bounds for random deletions

Take a list of $n$ elements of an abelian group. Write $L(F)$ for the minimum number of positions to delete from $F$ so that all binary sums on the remainder are distinct. Fix $1\le b\le n$, let $U$ be the uniform law of a $b$-set $I$, and write $`\ell=\mathbb E_U L(I)`$. We give two lower bounds for $\ell$ by forcing defects on smaller sets.

## The cost of two overlapping supports

Let $\mu$ be any probability law on sets of size at most $b$. Draw $F,F'$ independently from $\mu$. Set

~~~math
   p_j=\binom bj/\binom nj,\qquad
   W(F,F')=\frac{p_{|F\cup F'|}}{p_{|F|}p_{|F'|}},\qquad
   h=\mathbb E_\mu L(F).
~~~

Here $`p_j=0`$ for $b\lt j\le n$. Write $V$ for the law obtained by drawing $F$ and then a uniform $b$-set containing $F$. For $h>0$ we have

~~~math
               \boxed{\displaystyle
        \ell\ge\frac{h^2}{\mathbb E\,|F\cap F'| W(F,F')}.}             \tag{1}
~~~

In particular every support of a nonempty signed return has charge at least one. More generally if $M$ signings of $F$ give a common sum and doubling is injective in the group, then $`L(F)\ge\log_2 M`$. Fixing the signs on a minimum deletion determines the signs on its complement by distinctness of the binary sums. The same argument works without the doubling assumption for $M$ binary words giving a common sum.

For each $I$ choose a minimum deletion $`D_I`$. When $F\subseteq I$ we have $`|F\cap D_I|\ge L(F)`$. Put

~~~math
         a_i(I)=\sum_{F\ni i}\frac{\mu(F)}{p_{|F|}}
                                      \mathbf1_{\{F\subseteq I\}} .
~~~

Thus $`h\le\mathbb E_U\sum_{i\in D_I}a_i(I)`$. Cauchy–Schwarz bounds the square by $`\ell\,\mathbb E_U\sum_i a_i(I)^2`$. Expanding gives (1).

For $`|F|=k>0`$ define the normalized cost

~~~math
                  B=\frac b{k^2}\,\mathbb E\,|F\cap F'| W(F,F').
~~~

It satisfies $B\ge1$, with equality for uniform $k$-sets. Indeed $`\mathbb E_U\sum_i a_i(I)=k`$, and there are at most $b$ nonzero terms. Uniform sampling gives $`a_i(I)=k/b`$ throughout $I$. Therefore (1) gives $\ell/b\ge(h/k)^2/B$. This estimate allows large supports if their defects are proportional to their sizes. For laws on $b$-sets alone the best right side of (1) is $`\mathbb E_U[L(I)^2]/b`$, by Cauchy–Schwarz, attained by weighting $U$ proportionally to $L(I)$ when $\ell>0$.

## The entropy paid by the output

Write $`D(V\Vert U)=\mathbb E_V\ln(V/U)`$. For every $t>0$,

~~~math
      t h-D(V\Vert U)\le \ln\mathbb E_U e^{tL(I)},\qquad
      \boxed{\displaystyle \ell\ge h-\sqrt{bD(V\Vert U)/2}.}         \tag{2}
~~~

The first inequality follows by comparing $V$ with the law proportional to $e^{tL} U$ and using $L(I)\ge L(F)$ in the construction of $V$. Equality holds for that tilted law taken as $\mu$ on $b$-sets. For the second inequality expose the uniform sample in order. Conditional means of $L(I)$ after any two possible next draws differ by at most one. Couple the remaining draws by swapping these two positions, so the final sets are identical or differ by one exchange. An exchange changes $L$ by at most one since adding one site increases it by zero or one. The martingale differences therefore have conditional range of length at most one. Hoeffding's lemma bounds the log moment in (2) by $t\ell+bt^2/8$. Optimize over $t$.

For any integer $1\le j\le b$ there is also an exact threshold identity,

~~~math
 \boxed{\displaystyle
   -\ln U\{L(I)\ge j\}
       =\min_{\mu:\ L(F)\ge j\ {\rm a.s.}} D(V\Vert U)
       =\min_{\mu:\ L(F)\ge j\ {\rm a.s.}}\ln\mathbb E\, W(F,F').}   \tag{3}
~~~

Use infinity for an empty minimum. The output lies in the event, so relative entropy is at least the negative log probability. Moreover $`V(I)/U(I)=\sum_{F\subseteq I}\mu(F)/p_{|F|}`$, giving

~~~math
              D(V\Vert U)\le\ln\mathbb E_U(V/U)^2
                          =\ln\mathbb E\,W(F,F').
~~~

Both bounds are equalities when $\mu$ is $U$ conditioned on the event.

## At the prime and sample size of the deletion test

For the list of powers in [the deletion test (15)](a-growing-exponent-for-signed-returns-at-every-prime.md#a-power-of-the-original-multiplier), let $d=n-L([0,n))$, $\delta=d/n$, $R=\ln(1/\delta)$ and $b=\lfloor d\exp(-\sqrt R\ln R)\rfloor$. Take $b\ge1$. If for some $A>0$ one finds a law on $k$-sets with $h/k\ge\delta^A$ and $B\le\delta^{-A}$, then $\ell/b\ge\delta^{3A}$. Alternatively it suffices to force $L(F)\ge b\delta^A$ almost surely with $D(V\Vert U)\le A R$, since (3) gives $\ell/b\ge\delta^{2A}$.

Conversely suppose $\ell/b\ge\delta^A$. Take $k=b-\lfloor b\delta^A/2\rfloor$ and start with a uniform $k$-set. Its mean loss is at least $b\delta^A/2$ by deleting $b-k$ sites from a uniform $b$-set. Hence with probability $q\ge\delta^A/4$ its loss is at least $b\delta^A/4$. Condition the $k$-set on this event to obtain $\mu$. Then $V/U\le1/q$ and $`a_i(I)\le k/(bq)`$, giving

~~~math
         D(V\Vert U)\le\ln(1/q),\qquad B\le1/q.
~~~

Thus both tests are necessary up to changing fixed powers. This argument permits $k$ close to $b$. It does not guarantee a law on much smaller sets.

Finally on the powers supplied by [(14) in the same note](a-growing-exponent-for-signed-returns-at-every-prime.md#a-power-of-the-original-multiplier), (2) at $t=1$ gives, for **every** such construction,

~~~math
        D(V\Vert U)\ge h-d\exp(-c_2 R\ln R).
~~~

In particular it would suffice for uniform exponential growth to force $h\ge b\delta^A$ while spending at most $(1-\epsilon)h$ in output entropy for fixed $A,\epsilon>0$ on every sufficiently small $\delta$ in that test. Constructing the required laws remains open.
