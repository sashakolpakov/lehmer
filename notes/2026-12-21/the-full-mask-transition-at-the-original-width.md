# The full mask transition at the original width

## A finite statement using one count of equalities

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and let $x$ have order at least $n$ modulo $p$. For a binary word $B$ write $Y(B)=\sum_{i=0}^{n-1}B_i x^i$. Define

~~~math
     a=-\frac1n\ln\left(4^{-n}\#\{(B,B'):Y(B)=Y(B')\}\right),
      \qquad s=\frac1n\ln\#\{Y(B)\}.
~~~

Use all ordered pairs of binary words. Choose $q$ independent uniform subsets of the $n$ positions. Write $Y_q(B)$ for the vector of masked sums of the same word, one sum per subset. Let $N_k$ count words in $`\{-1,0,1\}^n`$ with exactly $k$ nonzero entries whose masked sums all vanish. The same definitions apply at a nontorsion algebraic unit with arbitrary width $n$.

**Theorem.** Uniformly as the integer $q$ tends to infinity, for every fixed $z>0$,

~~~math
   \boxed{\begin{aligned}
     \frac1n\ln\mathbb E\sum_{k=0}^n N_k z^k
                     &=(\ln(1+2z)-q a)_++o(1),
     \\ -\frac1n\ln\max_y\Pr_B(Y_q(B)=y)
                     &=\min\{\ln2,q a\}+o(1).
   \end{aligned}}                                                     \tag{1}
~~~

The first line averages over the subsets. The second holds with probability at least $1-e^{-n}$ over the subsets, for a uniform word $B$ independent of them. It holds simultaneously for every Rényi entropy from Shannon through negative log peak after division by $n$. No extra factor condition and no bound on the rate of decrease of $a$ are imposed. In particular there is no enlargement of the original prime bit length.

If $a\to0$ and $a^2/h_n\to0$, where $h_n$ is the minimum positive log Mahler measure through degree $n$, then $a\sim s$ and **both lines hold with $s$ in place of $a$**. This applies in particular for $s=o((\ln\ln n/\ln n)^{3/2})$. It removes the additional cancellation hypothesis in the [earlier full transition (5)](the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#the-full-transition-and-the-first-slope).

## Comparing the first slope with the collision count

Use $C_v(n)$ and $t$ from the [first-slope theorem](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) for the integer kernel of the given reading, allowing $t=\infty$ if the kernel is zero. Set $u=\ln\sqrt2$. By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) we have

~~~math
        n a\le ns\le 2C_u(n)\le96na .                                \tag{2}
~~~

First $t\to0$ if and only if $a\to0$. One direction follows from $C_u(n)\ge n\min(u,t)$. For the other, at a unit use the first-slope theorem. At a prime take the greatest-rank minimizer at $t$ and adjoin its shifts by zero through $n$ in length $2n$. Each added rank costs at most $t$ in log determinant by the quotient property. Every coordinate of the enlarged word lies in a translated active set, since the minimizing rows use both endpoints by maximality and invertibility of $x$. The squared length of every coordinate projection off the enlarged span is at most $2t$. Thus its codimension is at most $4nt$, giving $C_u(n)\le C_u(2n)\le2nt+4unt$ by the trial and width monotonicity.

If $a\to0$, the [exact lift (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word) identifies all costs and minimizers through $u$ with those of a nontorsion unit at the same width. This includes the first slope since it is below $u$ and equals the last parameter with $C_v(n)=nv$. We may therefore apply the [interval theorem (1)](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) in both settings. It gives

~~~math
                 C_v(n)=n\min\{v,t\}+o(nt)\qquad(0\le v\le u).
~~~

The negative log peak of $Y$ is at least $(1-o(1))C_{\sqrt t}(n)$ by the [scalar bound (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/t\rfloor$. Indeed the absolute characteristic function of a bit is at most $\exp(-(1-\cos y)/4)$ at angle $y$, so Fourier inversion gives the comparison. Conversely the Shannon entropy is at most $nt+o(nt)$. Use the fitting shifts of the first-slope gcd in the lifted kernel. Their log covolume is $nt+o(nt)$ and codimension $o(nt)$. The [projection entropy bound](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) gives the assertion. As collision entropy lies between the two, we get

~~~math
             a\sim t,\qquad
             C_v(n)=n\min\{v,a\}+o(na)\qquad(0\le v\le u).             \tag{3}
~~~

Here the error can be made zero for $v\le t$ if one uses $t$ in place of $a$ in the minimum.

## From one equality count to arbitrarily many rows

For any fixed $c>0$ it follows that, uniformly as $q\to\infty$,

~~~math
                q C_{c/q}(n)/n=\min\{c,qa\}+o(1).
~~~

Indeed when $qa$ stays bounded, (3) applies. When $qa\to\infty$, necessarily $qt\to\infty$ by the comparison above, and the zero lattice minimizes at $c/q$. These alternatives exhaust subsequences. The [arbitrary-list formulas (1) and (5)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md) give (1) with $c=\ln2$ and $c=\ln(1+2z)$ respectively. The support substitution follows from (2) and the [lattice comparison at the original width](the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#a-transform-of-random-subset-tests). Along subsequences where $qa\to\infty$, also $qs\to\infty$ and both truncated expressions have already reached their endpoints.

### A fixed fraction of the information in a binary word

Fix $0<\theta<\ln2$. Let $m_\theta$ be the minimum number of subsets, now chosen deterministically, such that no fiber of the joint reading contains more than $2^n e^{-n\theta}$ binary words. The minimum exists since one can read individual positions. At every sequence with $a\to0$,

~~~math
                       \boxed{m_\theta a\longrightarrow\theta.}        \tag{4}
~~~

In fact, each masked reading has Shannon entropy at most that of the full word sum $Y$, by adding the independent remaining bits and conditioning. Subadditivity of entropy and the upper estimate before (3) show $n\theta\le m_\theta (1+o(1))na$. Conversely take $q=\lceil(\theta+\epsilon)/a\rceil$ in (1) for any fixed $0<\epsilon<\ln2-\theta$. This proves the matching upper limit, even with independent random masks.

Uniform exponential growth is equivalent to boundedness of $m_\theta$ over all eligible primes and multipliers. Indeed $m_\theta s\ge\theta$ by counting outputs. If $s$ is uniformly bounded below then so is $a$ by (2), and the uniform error in (1) permits one sufficiently large fixed $q$ for all these inputs. The estimates quantify the cost if it diverges. They leave open whether it is bounded.

## The positive real moments

For the independent signed word $V$ with weights $1,z,z$ at $0,1,-1$ let $P(V)$ be the chance of vanishing on a single random subset and put $\Psi(q)=-\ln\mathbb E P(V)^q$. Uniformly as $a\to0$,

~~~math
    \boxed{\displaystyle
      \sup_{q>0}\left|\frac{\Psi(q)}{n\min\{qa,\ln(1+2z)\}}-1\right|
                    \longrightarrow0.}                               \tag{5}
~~~

For $b=\lceil\ln(1+2z)/a\rceil$, (1) gives $\Psi(b)\sim n\ln(1+2z)$. The function is concave and increasing with $\Psi(0)=0$, and is at most $n\ln(1+2z)$ by the zero word. Its derivative at zero is at most the Shannon entropy of $Y$. Indeed conditional on the support, writing the signs as twice fair bits minus one identifies $P(V)$ with the mass of the realized reading on that support by a uniform flip, as in the [reciprocal moment proof](the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#a-transform-of-random-subset-tests). That conditional entropy is at most the full Shannon entropy. The chord from zero to $b$, the tangent at zero, and monotonicity beyond $b$ now prove (5). This includes any fixed positive number of tests.
