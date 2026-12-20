# Ordinary collision probabilities on both sides of a prime reduction

At small collision rates there is one algebraic unit for which the collision probabilities on all masks of the powers, even on a longer window, agree with those at the prime up to a doubly exponentially small error **per digit in their logarithms**. This also applies to many independent copies of the same mask.

## A bound for a single displacement

Let $B,B'$ be independent fair binary vectors of length $m$, and write $Z$ for the sum of $q\ge1$ independent copies of $B-B'$. Let $U$ be a sublattice of $\mathbb Z^m$ and let $\Pi$ be orthogonal projection off its real span. For any $w\in\mathbb Z^m$ we have

~~~math
          \boxed{\displaystyle
      \Pr(Z\in w+U)\le e^{-\|\Pi w\|^2/(2q)}\Pr(Z\in U).}             \tag{1}
~~~

Here is the [Fourier tilting calculation](../2026-12-19/a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-entropy-of-a-return-and-its-linear-forms) for this displacement. For $v$ in the image of $\Pi$, tilt by $e^{\langle v,Z\rangle}$ and integrate characters on the compact dual of $\mathbb Z^m/U$. On the indicated coset the tilt is $e^{\langle v,w\rangle}$. If $y_i$ denotes the value of the character on coordinate $i$ in turns, the absolute value of the tilted one-site transform for one copy is

~~~math
           \cos^2(\pi y_i)+\sinh^2(v_i/2).
~~~

Expand over the $qm$ factors after taking absolute values. In a term omitting $k$ cosine factors, the integral of the remaining factors is the return probability with those $k$ difference digits removed. It is at most $2^k\Pr(Z\in U)$, by requiring each removed digit to be zero. Summation gives

~~~math
      e^{\langle v,w\rangle}\Pr(Z\in w+U)
        \le \Pr(Z\in U)\prod_i\cosh(v_i)^q
        \le \Pr(Z\in U)e^{q\|v\|^2/2}.
~~~

Take $v=\Pi w/q$. This proves (1) even if the quotient has torsion.

## A uniform comparison for all masks

Let $p$ be an odd $n$-bit prime and let $x$ have order at least $n$ in the prime field. For a set $I$ of exponents and a multiplier $z$ let $K_{I,q}(z)$ be the negative logarithm of the probability that two independent sums, each of $q$ independent fair subsets of the powers in $I$, agree. Use a subscript $N$ for the prefix of length $N$.

Suppose $a=K_{N,1}(x)/N$ is sufficiently small for some $N\le n$ and put $L=\ln(1/a)$. There are absolute $c_1,c_2,C>0$ and one nontorsion algebraic unit $\beta$ reducing to $x$ for which

~~~math
      \boxed{\displaystyle
       0\le K_{I,q}(\beta)-K_{I,q}(x)
          \le C|I|\exp\left(-c_2\frac{e^{2c_1 L/a}}q\right)}           \tag{2}
~~~

simultaneously for every $I\subseteq[0,\lfloor c_1 n/a\rfloor)$ and every positive integer $q\le e^{2c_1 L/a}$. The negative logarithms are natural. In particular $q=1$ concerns ordinary subsets. The small error does not imply that every individual binary equality lifts.

To prove the claim, use the [exact lattice profile theorem (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). The lattice cost there divided by $n$ is at most $48 K_{n,1}(x)/n\le96a$, by the [atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and by requiring separate agreement on consecutive blocks of length at most $N$. Thus we can use one $\beta$ for all the indicated masks at threshold $t=c_1 L/a$ for a sufficiently small absolute $c_1$.

Write $\Lambda_z$ for the integer relations on the mask at $z$. Let $U$ be the common greatest-rank minimizer, inside either $\Lambda_x$ or $\Lambda_\beta$, of

~~~math
               \ln\det U+(|I|-\mathrm{rank}\,U)t .
~~~

Then $U\subseteq\Lambda_\beta\subseteq\Lambda_x$, and $U$ is primitive in $\Lambda_x$ since saturation there can only improve the determinant. With $\Pi$ as in (1), the lattice $J=\Pi\Lambda_x$ has every rank-$`l`$ sublattice of determinant at least $e^{tl}$. Indeed its preimage in $\Lambda_x$ has determinant equal to that sublattice determinant times $\det U$, by orthogonal projection. Compare the objective with the minimum.

Each $\gamma\in J$ corresponds to a single coset of $U$ in $\Lambda_x$. Therefore (1) gives

~~~math
      \frac{\Pr(Z\in\Lambda_x)}{\Pr(Z\in\Lambda_\beta)}
        \le\frac{\Pr(Z\in\Lambda_x)}{\Pr(Z\in U)}
        \le\sum_{\gamma\in J}e^{-\|\gamma\|^2/(2q)} .
~~~

Apply the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) to $e^{-t}J$. Its rank is at most $|I|$. The log of this last sum is at most $-\mathrm{rank}(J)\ln(1-\exp(-c e^{2t}/q))$ for an absolute $c>0$. This proves (2) and allows replacement of $|I|$ on the right by $\mathrm{rank}(J)$.

The same reasoning compares the probability at the prime directly with that for $U$. It also gives, for $0\le u\le1/(4q)$,

~~~math
       \ln\mathbb E\left[e^{u\|\Pi Z\|^2}\mid Z\in\Lambda_x\right]
                        \ll \mathrm{rank}(J)\exp(-c e^{2t}/q).
~~~

Indeed insert the exponential weight in the coset sum and keep the zero coset in the denominator.
