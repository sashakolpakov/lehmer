# One binary collision and one prime stride at the same multiplier

There is an exact limiting exponent that needs just two tests for equality of sums. The first test permits only binary digits. The second test uses one prescribed prime stride. The lengths in the two tests can be the same, or both can grow arbitrarily slowly compared with the stride.

## The finite problem

For every sufficiently large prime number $\ell$ choose an integer $s=s(\ell)$ with $s\to\infty$ and $s\le\ell-1$. Consider primes $p$ of bit length $\ell^4$ and multipliers $x$ of order at least $\ell^4$ modulo $p$. Retain only pairs for which the first $s$ powers have a binary collision,

~~~math
             \sum_{j=0}^{s-1} b_j x^j=0\bmod p,\qquad
              0\ne b\in\{-1,0,1\}^s .
~~~

At those very same pairs use the steps $1,x^\ell,\ldots,x^{(s-1)\ell}$. Let $Z_\ell$ be the smallest integer $h\ge1$ such that at some retained pair there is a second collision,

~~~math
       \sum_{j=0}^{s-1} a_j x^{j\ell}=0\bmod p,\qquad
                0\ne a\in\{-h,\ldots,h\}^s .
~~~

Take infinity if no pair was retained. The search is finite since $h=p$ always gives a relation at any retained pair. The step length is fixed in advance without looking at $x$.

**Remaining inequality.** Prove that for some $c>0$ at infinitely many prime indices $\ell$, **every** retained pair has all sums distinct at stride $\ell$ with digits $0,\ldots,\lfloor e^{c\ell}\rfloor$. One can take $s=\ell-1$ throughout.

Equivalently $Z_\ell>e^{c\ell}$ at those indices. The following is the reason even a sparse subsequence would suffice.

## Exact limiting rate

Let $`H_*`$ be the infimum of the log Mahler measure over nontorsion algebraic units. Then

~~~math
                   \boxed{\displaystyle
                 \lim_{\substack{\ell\to\infty\\ \ell\ \mathrm{prime}}}
                        \frac{\ln Z_\ell}{\ell}=H_* .}                 \tag{1}
~~~

Here is a version with a finite error. Let $\mathcal P_\ell$ be all irreducible monic integer polynomials that divide a nonzero signed polynomial witnessing a first collision and vanish modulo the same $p$ at the same $x$. Let $h_\ell$ be the least log measure of these factors. For all sufficiently large prime indices this family is nonempty and

~~~math
       \boxed{\displaystyle
             \ell h_\ell-\tfrac12\ln s
                  \le\ln Z_\ell\le\ell h_\ell+(s-1)\ln2.}             \tag{2}
~~~

The rate in (1) holds even if the upper error in (2) is of order $\ell$. The proof of the limit takes each fixed polynomial separately. By the [ordinary subset sum equivalence](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence), positivity in (1) is precisely uniform exponential growth for the ordinary binary question.

## Why the stride preserves the degree

Trim the first relation by removing initial and terminal zeros. Up to sign it is monic with unit constant term. At least one irreducible factor $P$ vanishes at $x$ modulo $p$. Every such factor gives an algebraic unit $\alpha$ of degree $d\le s-1\le\ell-2$. It cannot be cyclotomic. Indeed the order would divide the conductor $b$ and the degree would be $\varphi(b)\ge b/(1+\log_2 b)$ with $b\ge\ell^4$. Write $H=\ln M(P)$, so $H\le\tfrac12\ln s$ by Parseval and Jensen on the first relation.

Let $K=\mathbb Q(\alpha)$, $E=\mathbb Q(\alpha^\ell)$, $e=[K:E]$. The relative norm $N_{K/E}(\alpha)$ divided by $\alpha^e$ is an $`\ell`$th root of unity in $K$, since all the conjugates over $E$ have the same $`\ell`$th power. If it were nontrivial, $K$ would have degree at least $\ell-1$. Thus $\alpha^e\in E$. Since $e\le d<\ell$ and $\ell$ is prime, Bézout gives $\alpha\in E$. In particular

~~~math
                  \deg(\alpha^\ell)=d,\qquad
                  \ln M(\alpha^\ell)=\ell H .                         \tag{3}
~~~

This is where the one-position shortening to $\ell-1$ removes the issue of degree loss.

## The second collision

Suppose the second relation has height $h$ and polynomial $G(T)=\sum_{j<s}a_jT^j$. For the lower bound it suffices to consider $\ln h<\ell H$. Then the norm of $G(\alpha^\ell)$, if nonzero, has log absolute value bounded by

~~~math
       d\ln(sh)+(s-1)\ell H=O(\ell^2\ln\ell)<\ln p .
~~~

The norm is divisible by $p$ since $P(x)=G(x^\ell)=0\bmod p$, a contradiction. Thus $G$ vanishes at $\alpha^\ell$. By Gauss's lemma, (3) and the coefficient norm bound,

~~~math
                   e^{\ell H}\le M(G)\le\|a\|_2\le\sqrt s\, h.
~~~

This works for every marked factor of the first relation. In the other direction the minimal polynomial of $\alpha^\ell$ has degree $d<s$, coefficient sum at most $2^d e^{\ell H}$ in absolute values by expanding its linear factors, and vanishes at $x^\ell$ modulo $p$ because its composition with $T^\ell$ is divisible by $P$. This proves (2) when the family is nonempty.

In particular the [degree lower bound on measure](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md) already gives uniformly

~~~math
               \ln Z_\ell\gg\ell\left(\frac{\ln\ln s}{\ln s}\right)^3
~~~

as $s\to\infty$. What is missing is a lower bound by a constant times $\ell$ independent of $s$.

## The reverse limit and the generating function

Fix a nontorsion unit $\alpha$ of degree $d$ and log measure $H<0.4$. Such units approach $`H_*`$ since the degree-ten example has log measure below $0.163$. For this fixed unit there is a signed relation of finite width. Indeed the [embedding count](a-common-injectivity-scale-for-all-later-low-entropy-words.md#comparing-a-unit-at-an-earlier-width-to-its-limiting-rate) gives at most $(C w)^d e^{wH}$ binary readings at width $w$, eventually fewer than $2^w$.

By the [fixed-field prime count after (5)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-uniform-sum-over-the-degrees), at every sufficiently large bit length there is a prime with a reducing root of the minimal polynomial of $\alpha$ of order at least that bit length. Use bit length $\ell^4$. Once $s$ exceeds both $d$ and the fixed collision width, this gives a retained pair. The upper construction for this one polynomial gives

~~~math
                       \ln Z_\ell\le\ell H+d\ln2 .
~~~

Take the upper limit first and then the infimum over the fixed units. The lower limit is at least $`H_*`$ by (2) and $`h_\ell\ge H_*`$. This proves (1).

Thus the series $\sum_{\ell\ \mathrm{prime}} z^\ell/Z_\ell$ has radius exactly $`e^{H_*}`$ by the root test. The Abelian direction takes (1) to the radius. The reverse conclusion from even an infinite subsequence of good coefficients relies on the genuine limit in (1). It would fail for arbitrary coefficients.
