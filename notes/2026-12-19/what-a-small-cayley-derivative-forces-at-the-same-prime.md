# What a small Cayley derivative forces at the same prime

The derivative test has a local inverse. It produces a polynomial at the multiplier being tested, with quantitative control of the degree, the log measure and the relations that have to vanish in characteristic zero. No minimization over primes or multipliers is needed.

## Statement

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ of order $r\ge n$. Use the additive Cayley graph with generators $\pm x^i$, $0\le i<n$, and write $D(v)$ for distance from zero. In terms of the [distance polynomial](one-abel-derivative-of-the-cayley-distance-polynomial.md#the-graph-question), put

~~~math
      Z(z)=\sum_{v\in\mathbb F_p}z^{D(v)},\qquad
      A=\ln Z(1/2),\qquad f=A/n,\qquad
      R=\frac{2 Z(1/2) A}{Z'(1/2)} .
~~~

Uniform growth asks for an absolute upper bound on $R$.

**Theorem.** If $R\to\infty$ along any sequence of inputs, then

~~~math
 \boxed{\displaystyle
        f\le(e+o(1))R e^{-R},\qquad
        r\ge\left(\frac{\ln2}{e}-o(1)\right)\frac{n e^R}{R}.}       \tag{1}
~~~

At the same primes there exist nontorsion algebraic units $\beta$ reducing to $x$ with

~~~math
 \boxed{\begin{aligned}
     \ln M(\beta)&\le (1+o(1)) f,
     \\ d=\deg\beta&\ll n f^{4/3}(\ln(1/f))^{1/3}
                          \ll n R^{5/3}e^{-4R/3}.
 \end{aligned}}                                                     \tag{2}
~~~

For some absolute $c>0$, every nonzero integer polynomial $B$ satisfying

~~~math
      \deg B\le c n/f,\qquad
      \ln\|B\|_2\le \frac{c}{f^{4/3}(\ln(1/f))^{1/3}}
~~~

obeys

~~~math
       \boxed{\displaystyle
        B(x)=0\bmod p\quad\Longleftrightarrow\quad B(\beta)=0.}        \tag{3}
~~~

Here the norm is the Euclidean norm of the coefficients. The degree and norm cutoffs are at least $c'n e^R/R$ and $\exp(c'e^{4R/3}/R^{5/3})$, respectively, for another absolute $c'>0$. The conclusions (2) and (3) in terms of $f$ alone hold whenever $f\to0$.

## The tangent bound

Set $F(t)=\ln Z(e^{-t})$ and $t=\ln 2$ for the evaluation. By convexity, with $T=t+R-1$ and $R>1$,

~~~math
          F(T)\ge F(t)+(T-t)F'(t)=A/R .
~~~

Counting all integer coefficient vectors by their one-norm gives
$F(T)\le n\ln((1+e^{-T})/(1-e^{-T}))$. This is $(e+o(1))n e^{-R}$ for $R\to\infty$. This proves the first bound of (1). In what follows suppose only $f\to0$.

## Lifting the graph constraint

Let $g$ be the binary log count divided by $n$. Take $b$ the largest number of positions on which all subset sums are distinct. Using these $2^b$ vertices in the distance polynomial gives $e^A\ge(1+1/2)^b$. Hence by the [binary Sauer bound](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support),

~~~math
           g\le (b/n)\ln(en/b)\ll f\ln(1/f).                         \tag{4}
~~~

Use the [common lift at the binary rate](a-common-lift-from-a-single-sparse-binary-count.md#statement) on the full interval. We recall which lattice produces the unit, since the norm cutoff in (3) depends on it. Write $\Lambda$ for the kernel of evaluation at $x$ on $\mathbb Z^n$. At a threshold $s$ take a greatest-rank minimizer $L_s$ of

~~~math
                 \ln\det L+s(n-\mathop{\mathrm{rank}} L)
                         \qquad(L\subseteq\Lambda),
~~~

with Euclidean covolume in the span. The [choice of threshold](a-common-lift-from-a-single-sparse-binary-count.md#translating-the-mask-before-lifting) gives $s\gg\ln(1/g)/g\gg1/f$. The primitive polynomial gcd of its rows vanishes at $x$ and has a nontorsion unit factor reducing to $x$ by the [one-factor argument](a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection). Every nonzero projected kernel vector perpendicular to the span of $L_s$ has length at least $e^s$, by comparing against the lattice obtained by adjoining one lift. In particular relations of degree below $n$ with norm below $e^s$ vanish at the lift. We will extend the width and norm cutoffs after the degree estimate.

In fact let $G$ be the full nontorsion part of this primitive gcd, including multiplicities. It is monic up to sign with constant term a unit. To check this directly, put $a=\ln\sqrt2$. By the [binary comparison and nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $L_a\subseteq L_s$, its rank is $n-O(ng)$ and $\ln\det L_a\le48ng$. In an integral basis of increasing top degree with distinct leading positions, each orthogonal residual is divisible over the reals by the full primitive gcd. Its leading coefficient is a nonzero integral multiple of the leading coefficient of that gcd. Hence its coefficient norm is at least the gcd's Mahler measure by Gauss's lemma, Jensen and Parseval. Multiplying over the basis bounds the log measure by $O(g)$. The variable cannot divide the gcd since the minimizing lattice uses the first coordinate. A nonzero constant coefficient and the leading coefficient are then both signs for small $g$. In particular $h=\ln M(G)=O(g)\to0$.

Within every field fiber of binary words, the log number of distinct readings modulo $G$ is at most $n\epsilon$ with $\epsilon=40s e^{-2s}=o(f)$. This is the same [projection estimate](a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) as for one factor. Two words giving the same projection have a difference in the real span of the rows and hence divisible by $G$.


## Getting coefficient one on the whole log measure

Take independent Bernoulli digits of bias $\lambda f$ with fixed $\lambda>0$, and let $Y$ be the field reading. Comparison against the probability law $2^{-D(v)}/Z(1/2)$ gives

~~~math
        \mathsf H(Y)\le A+(\ln 2)\mathbb E D(Y)
                      \le (1+\lambda\ln 2)nf.
~~~

By the field fiber bound, the reading at the multiset of contracting roots of $G$ has entropy at most $(1+\lambda\ln 2+o(1))nf$. Its total contraction mass is $h$ since $G$ has unit constant term. If $h/f$ were unbounded along a subsequence, pass further so it tends to infinity. Then [the small-bias estimate (2)](sparse-entropy-for-a-finite-list-of-contracting-roots.md#statement) contradicts the last upper bound. On any subsequence with $h/f$ bounded above and bounded away from zero, (1) of that theorem gives the lower bound $(1-o(1))nh$. We obtain $\limsup h/f\le1+\lambda\ln2$. Sending $\lambda\downarrow0$ proves

~~~math
                 \ln M(G)\le(1+o(1)) f .
~~~

In particular this holds for the factor producing $\beta$ in (2).

## Degree and order

The binary log support at $\beta$ is at most $n(g+\epsilon)$ by the fiber bound. Thus $d=o(n)$ by independence of the first $d$ powers. Write $u=d/n$. The [degree-uniform fourth root estimate (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives

~~~math
       (u\ln(1/u))^{3/4}\ll g+\epsilon\ll f\ln(1/f).
~~~

In particular $u\le f$ eventually. Dividing the bound for $u\ln(1/u)$ by $\ln(1/f)$ proves (2). Finally the nonzero norm of $\beta^r-1$ is divisible by $p$. Therefore

~~~math
     (n-1)\ln 2\le\ln p\le d\ln 2+r\ln M(\beta),
               \qquad r\ge(\ln2-o(1))n/f .
~~~

This proves the second bound in (1).

## Extending the exact relations

If $B(x)=0\bmod p$ but $B(\beta)\ne0$, the nonzero algebraic integer has norm divisible by $p$. At an embedding with value $z$ of $\beta$, the absolute value of the evaluation is at most $`\|B\|_1\max(1,|z|)^{\deg B}`$. Since the coefficients are integers, $`\|B\|_1\le\|B\|_2^2`$. Thus

~~~math
      (n-1)\ln2
        \le \ln p\le 2d\ln\|B\|_2+(\deg B)\ln M(\beta).
~~~

The bounds (2) make the right side $O(cn)$ under the two cutoffs, impossible for small enough absolute $c$. The reverse implication follows by reduction. This gives (3) without a factor depending on the width in the comparison of norms.

Thus a large ratio at any prime forces an exponentially small log measure in $R$ up to the indicated linear factor. The estimate does not bound $R$ independently of the degree.
