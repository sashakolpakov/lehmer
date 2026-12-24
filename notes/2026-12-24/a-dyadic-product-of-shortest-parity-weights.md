# A dyadic product of shortest parity weights

## All ordinary alphabets from one distribution

At an odd prime $p$ with bit length $n$ take $x$ of order at least $n$. For a uniform binary pattern $\epsilon$ of length $n$ use the least squared length

~~~math
       D^2=\min\left\{\sum_{i\lt n}a_i^2:
             a\in\mathbb Z^n,\ a\equiv\epsilon\bmod2,\quad
                         \sum_{i\lt n}a_i x^i=0\bmod p\right\}.
~~~

With **only** this distribution and $p$, form the function

~~~math
       R(w)=\ln p+\sum_{j=0}^\infty
                      \ln\mathbb E\exp(-w4^{-j}D^2),\qquad w\ge0.
~~~

It is continuous and decreasing, with tail after indices $`j<J`$ bounded in absolute value by $\tfrac43 w4^{-J}np^2$, since $p\epsilon$ is admissible. Choose the unique $`0<w_*<1`$ satisfying

~~~math
                 R(w_*)=nw_*\ln(\mathrm e/w_*) .                    \tag{1}
~~~

The right side increases from zero to $n$ and $`\ln p<n`$.

Put $`A=\sum_{i<n}\{0,x^i\}`$, $`S_q=\ln|qA|`$ for integer $q\ge1$, $`S=S_1`$, $s=S/n$ and $L=\ln(1/s)$. Thus $qA$ uses the digits $0,\ldots,q$.

**Theorem.** At every input $`R(w_*)\asymp S`$. As $s\to0$ we have uniformly for **all** $q\ge1$,

~~~math
 \boxed{\displaystyle
     S_q-O(S/L)\ \le\ R(w_*/q^2)
                    \ \le S_q+O\left(\frac{S\ln L}{L}\right).}        \tag{2}
~~~

In particular the relative error tends to zero, including when the log count loses a constant fraction on doubling the length. There is no need to determine $s$ to choose the scale in (1). The [integral for a hard radius cutoff](the-integral-of-the-missing-parity-bits-at-one-multiplier.md#recovering-the-ordinary-count) gives an alternative with a sharper lower error when the length doubling loss is small.

Uniform exponential growth is therefore equivalent to an absolute $`w_0\in(0,1)`$ with

~~~math
    p\prod_{j\ge0}\mathbb E\exp(-w_0 4^{-j}D^2)
                       \ge (\mathrm e/w_0)^{nw_0}
~~~

at all sufficiently large eligible inputs. This follows by monotonicity from $`w_*\ge w_0`$. We do not establish this uniform bound.

## The dyadic sum on a lattice

Consider a full Euclidean lattice $\Gamma$ in dimension $n$. Let $D$ be the length of a shortest vector in a uniformly random class of $\Gamma/2\Gamma$. Use the repeated log slopes $`\lambda_i`$ of the [orthogonal filtration](the-cost-of-random-coefficient-parities-at-one-prime.md#parity-classes-of-a-general-lattice). Set

~~~math
 B(a)=\min_{U\subseteq\Gamma}
          \big(\ln\det U+(n-\mathop{\mathrm{rank}}U)a\big)
     =\sum_i\min(\lambda_i,a),
 \qquad
 \mathcal R(a)=\ln\det\Gamma+\sum_{j\ge0}
                 \ln\mathbb E e^{-4^{-j} e^{-2a}D^2}.
~~~

The minimum is over sublattices, with covolumes measured in their spans. For any $a$ and $`r=\#\{i:\lambda_i>a\}`$ we have

~~~math
   \boxed{\displaystyle
    B(a)-O\left(r+\sum_{\lambda_i\le a}e^{2(\lambda_i-a)}\right)
               \le\mathcal R(a)\le B(a)+O(r).}                      \tag{3}
~~~

Indeed put $f(t)=-\ln\mathbb E e^{-e^{-2t}D^2}$, $`r_t=\#\{i:\lambda_i>t\}`$. The filtration through $t$ gives a primitive sublattice, and the [parity covering bound (5)](the-cost-of-random-coefficient-parities-at-one-prime.md#parity-classes-of-a-general-lattice) on it gives

~~~math
              f(t)\le r_t\ln2+C\sum_{\lambda_i\le t}e^{2(\lambda_i-t)}.
~~~

A fraction $`2^{-r_t}`$ of the classes have such representatives. In the reverse direction project onto the suffix above $t$. Its classes are uniform, and summing a Gaussian over the whole projected lattice bounds the sum over shortest representatives from above. Thus

~~~math
             f(t)\ge r_t\ln2-C\sum_{\lambda_i>t} e^{-2(\lambda_i-t)} .
~~~

For detail, with later blocks fixed, a block of slope $\lambda$ takes values in a translate of a lattice which after scaling by $e^{-\lambda}$ is weakly stable. The centered Gaussian sum is maximal by Poisson summation. By the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice), its log per dimension is $O(e^{-2(\lambda-t)})$ at this weight. Sum out the blocks from the earliest to the latest.

On adding over $t=a+j\ln2$, the main term is $`\sum_i(\lambda_i-a)_++O(r)=\ln\det\Gamma-B(a)+O(r)`$. Each slope above $a$ costs $O(1)$ in both errors by geometric summation. Each lower slope costs $`O(e^{2(\lambda_i-a)})`$ only in the upper estimate for $f$. This proves (3).

A useful bound valid even when $r$ is large is

~~~math
            \mathcal R(a)\ge B(u)-C n e^{2(u-a)}
                          \qquad(a\ge u+C_0) .                      \tag{4}
~~~

Indeed the contribution of each slope to the upper estimate for $`\sum_j f(a+j\ln2)`$ is at most $`(\lambda_i-a)_++C\min(1,e^{2(\lambda_i-a)})`$. For $`\lambda_i\ge u+C`$ the constant is absorbed by $`\min(\lambda_i,a)-u`$ if $a\ge u+C$. For the other slopes the exponential is at most $e^{2C}e^{2(u-a)}$.

## Choosing the scale at the prime

Use the lattice of relations in the definition of $D^2$. Its index $p$ is odd, so coordinate parities identify its classes modulo twice the lattice with the binary patterns, and $R(w)=\mathcal R(-\frac12\ln w)$. Put $u=\ln\sqrt2$ and let $M$ be the greatest-rank optimizer for $B(u)$, with codimension $k$. We have $S\le2B(u)\le96 S$ by the [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md).

For small $s$ we use the [ordinary rank bound and weighted count (4)](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel). In the form needed here,

~~~math
       k\ll S/L,\qquad
       S_q=\min_{M\subseteq U\subseteq\Gamma}
              \left(\ln Z(U)+r_U\ln q\right)+O(S/L),                \tag{5}
~~~

where $`r_U=n-\mathop{\mathrm{rank}}U`$ and $Z(U)$ is the sum of absolute maximal minors in any lattice basis. Indeed the cited optimizer contains $M$, and on these trials the weighted cost differs from the displayed objective by $O(k)$ by the minor comparison (3) there.

For a trial in (5) let $E$ have orthonormal rows spanning the orthogonal complement of $U$. The sum of its absolute maximal minors is $Z(U)/\det U$ by complementary minors. Each column has squared length at most $512s$ by the [endpoint argument (5)](../2026-12-23/a-projected-center-at-the-logarithmic-penalty.md#leverage-and-the-free-directions). To see the argument directly at the prime, minimize at price $256s\le u$ at width $\lfloor n/2\rfloor$. The cost there is at most $48S$ by binary comparison on the shorter interval, so the optimizer of greatest rank is nonzero. Both endpoints are active by translating toward any unused endpoint and using uniqueness by submodularity. Every fitting translate lies in $M$ by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Cutting the optimizer by setting an endpoint coordinate to zero drops one rank, so the quotient length is at most $e^{256s}$ by optimality. That length is the positive generator of its coordinate image divided by the norm of the projection of the coordinate vector onto its span. Thus the latter norm is at least $e^{-256s}$. Each site is such an endpoint, giving the claimed bound upon projecting off $U$.

The squared minors of $E$ sum to one, and each absolute minor is at most $`(512s)^{r_U/2}`$ by Hadamard. For the other direction apply Cauchy–Schwarz. Hence for $`r=r_U>0`$,

~~~math
    \tfrac r2(L-\ln512)\le\ln Z(U)-\ln\det U
                       \le\tfrac r2\ln(\mathrm e n/r).               \tag{6}
~~~

For $r=0$ the difference is zero.

Fix $w$ between $s/(4L)$ and $4s/L$ and put $a=\ln q+\tfrac12\ln(1/w)$. Then $a\ge u$ and

~~~math
        a=\ln q+\tfrac12(L+\ln L)+O(1).
~~~

The optimizer for $B(a)$ contains $M$ by nesting. Use it in (5) and apply the right of (6). The possible excess over $B(a)$ apart from the error in (5) is at most $\frac r2\ln(\mathrm e n w/r)\le nw/2$. Conversely, apply the left of (6) to the optimizer of (5), with $r\le k$. This gives

~~~math
         S_q-O(S/L)\le B(a)\le S_q+O(S\ln L/L).
~~~

In (3) all slopes above $u$ together cost $O(k)$, and those at most $u$ cost $O(nw)$ since $q\ge1$. This proves (2) with $w$ in the stated interval in place of $`w_*`$.

For $q=1$ this puts $R(w)=(1+o(1))S$ throughout that interval. At $w=c s/L$ the right side of (1) is $(c+o(1))S$ for $c=1/4,4$. By monotonicity $`w_*`$ lies between them, proving (2). Finally, if $s$ is bounded below, choose a sufficiently small absolute $w$ depending only on this lower bound. By (4) we have $R(w)\ge S/2-O(nw)>nw\ln(\mathrm e/w)$, so $`w_*\ge w`$. Now (1) and $`R(w_*)\le\ln p`$ prove the remaining constant-factor comparison.
