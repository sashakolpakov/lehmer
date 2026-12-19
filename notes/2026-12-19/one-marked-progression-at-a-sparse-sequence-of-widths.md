# One marked progression at a sparse sequence of widths

A single progression of only $(\log_2 n)^{64}$ sites suffices at a very sparse sequence of widths $n$. The prime still has exactly $n$ bits. We prove a two-sided comparison on partial sums, including any abrupt drops in the minimum. Hence the Abel criterion here needs no regularity assumption. We also give an exact identity with just one collision when larger primes are allowed.

## Tests on one residue class

For a prime $p$ of $n$ bits and $y\in\mathbb F_p^\times$ of order at least $n$, let $S_w(y)$ denote the log number of binary sums on the first $w$ powers starting at exponent zero. Let $\rho(n)$ be the minimum of $S_n(y)/n$ over these pairs. The question is whether this minimum is bounded away from zero.

Take $j_0=4096$ and for $i\ge1$ use

~~~math
   j_i=2^{j_{i-1}/128},\quad j=j_i,\quad n=2^j,\quad
         m=j^{64}=2^{j_{i-1}/2},\quad q=n/m.                           \tag{1}
~~~

All these numbers are integers. Mark just $0,q,2q,\ldots,(m-1)q$. Restrict the minimum defining $\rho(n)$ by any one of the following tests, giving a minimum $\rho_i^{\rm test}$, taken as infinity on the empty set.

1. At most $2^{m/2}$ different binary sums occur on the marked positions.
2. For independent fair bits, the sum on those positions has conditional entropy at most $10^{-4}m$ nats given the full sum.
3. In every pair of words with the same full sum, the marked sums are equal.

One may even require that every collision split separately on **all** classes modulo $q$. The tests may be chosen differently at different indices. For sufficiently small fixed $\tau>0$ put

~~~math
      P_i=\ln\frac{\min(\tau,\rho_i^{\rm test})}{\min(\tau,\rho(n))}.
~~~

Thus when the original minimum is below $\tau$, we need only consider the increase up to this fixed cap.

**Theorem.** For any of these choices we have

~~~math
 \boxed{\displaystyle
    \inf_{n\ {\rm sufficiently\ large}}\rho(n)>0
          \quad\Longleftrightarrow\quad
       \sum_i P_i<\infty
          \quad\Longleftrightarrow\quad
       \sup_{0\lt z<1}\sum_i P_i z^i<\infty .}                            \tag{2}
~~~

In particular it suffices to get $P_i=O(i^{-1-\epsilon})$ for any fixed $\epsilon>0$, with just the first test. This is still an open estimate in the small-rate regime. The sequence (1) lets the required relative error tend to zero very slowly as a function of the width.

## Why a single conditional entropy suffices

Use the [weighted lift on all masks](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at any pair of rate $u=S_n(y)/n<\tau$, with parameter $\lceil(\ln2)/u\rceil-1$. Taking $\tau$ sufficiently small, it gives a nontorsion algebraic unit $\beta$ of degree below $n$, log measure at most $u$, and

~~~math
                 S_J(\beta)\le S_J(y)+10^{-3}|J|                       \tag{3}
~~~

for every subset $J$ of the first $n$ positions. Here $S_J$ denotes log support on the indicated sites. The first test immediately gives a binary collision at $\beta^q$ within $m$ positions.

To see this also under the second test, let $f(A)$ be the entropy of the random binary sum on $A$. For disjoint sets $A,B$ the conditional entropy of the first sum given the combined sum is

~~~math
                         f(A)+f(B)-f(A\cup B).
~~~

This expression is nondecreasing under enlargement of either set while keeping them disjoint. Indeed $f$ is submodular by data processing, as [in the proof of (6)](the-summable-price-of-replacing-a-prime-entropy-test-by-exact-vanishing.md#how-the-entropy-test-passes-to-products).

For each $0\le b<q$, shift the whole test by $b$. Multiplication by $y^b$ preserves its value. Restrict both parts to the **same** interval $I=[q,n)$ of integer positions, contained in every translated interval $[b,n+b)$. The marked part now equals the class $I_b$ of $b$ in $I$. Thus each class sum has conditional entropy at most $10^{-4}m$ given the sum on $I$. The class sums are independent, and their total is determined by them. By subadditivity of conditional entropy,

~~~math
       \sum_b f(I_b)\le f(I)+10^{-4}qm\le (\tau+10^{-4})n .
~~~

All $q$ classes have $m-1$ positions and identical entropy by scaling. The [entropy to support inequality](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $S_{I_b}(y)\le 96 f(I_b)$. Consequently (3) gives

~~~math
             S_{m-1}(\beta^q)\le 96(\tau+10^{-4})m+10^{-3}m
                                       <(m-1)\ln2
~~~

eventually. This proves a collision. The remaining tests imply the second one.

## Removing the stride by a norm

Write $h_l$ for the minimum positive log Mahler measure of algebraic units through degree $2^l$, and take $r=\log_2 m$. The collision implies $[\mathbb Q(\beta^q):\mathbb Q]<m$. Put $F=\mathbb Q(\beta^q)$, $E=\mathbb Q(\beta)$, and $\gamma=N_{E/F}\beta$. This unit satisfies $\gamma^q=(\beta^q)^{[E:F]}$, so is nontorsion. Its absolute logarithmic height is $[E:F]$ times that of $\beta$. Its degree is at most $[F:\mathbb Q]$. Hence

~~~math
                   h_r\le\ln M(\gamma)\le\ln M(\beta)\le u.            \tag{4}
~~~

There is no prime or irreducibility condition on the stride in this implication. In particular we never need to know the exponent gcd of the lift.

## The estimate at every selected width

Let $t=30\log_2 j$, $g_l=\min(\tau,h_l)$ and $\delta_l=\ln(g_{l-1}/g_l)\ge0$ for $l\ge2$. For the original minimum the lift gives the lower bound $g_j$. For the restricted minimum (4) gives $g_r$. In both statements we cap the minimum at $\tau$.

For upper bounds use the [root trial at the original bit length](the-summable-price-of-replacing-a-prime-entropy-test-by-exact-vanishing.md#a-uniform-trial-for-exact-vanishing). For the unrestricted trial take a unit of measure logarithm $h_{j-t}$. For the restricted one take a unit $\alpha$ attaining $h_{r-t}$ and a root $\xi^q=\alpha$. This root has relative degree $q$. In fact if the relative degree were $e<q$, the relative norm would be a nontorsion unit in $\mathbb Q(\alpha)$ with log measure at most $(e/q)h_{r-t}$ by the preceding height calculation. This contradicts minimality. Thus $\ln M(\xi)=h_{r-t}$ and $`\deg\xi\le q\,2^{r-t}=n j^{-30}`$.

Both trials have degree at most $n j^{-30}$ and log measure at most $\ln((1+\sqrt5)/2)<\ln2$. As in the cited construction, the prime-count estimate gives a reduction at an $n$-bit prime and the norm bound preserves every binary collision in both directions and gives order at least $n$. In the restricted trial independence of the first $q$ powers over $\mathbb Q(\alpha)$ splits every collision on every class. For the first test, when $h_{r-t}<\tau$ the embedding box bound at $\alpha$ gives $S_m(\alpha)/m\le h_{r-t}+O(j^{-30}\ln m)<(\ln2)/2$. When $h_{r-t}\ge\tau$ the upper bound for the capped minimum is automatic.

The embedding bound at length $n$ costs $O(j^{-29})$ per site. Since $h_j\gg j^{-3}$ by the [degree estimate](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#choosing-a-degree-below-the-bit-length), taking log ratios yields

~~~math
           \sum_{r\lt l\le j-t}\delta_l-O(j^{-25})
                  \le P_i \le
           \sum_{r-t\lt l\le j}\delta_l+O(j^{-25}).                      \tag{5}
~~~

Here $r=j_{i-1}/2$ and $r-t=34j_{i-1}/128$. The lower intervals cover every sufficiently large integer, since $j_i-t_i>j_i/2$ eventually, with $t_i=30\log_2 j_i$. The upper intervals have multiplicity at most two eventually. In particular for all sufficiently large $N$,

~~~math
              \ln(1/g_{j_N-t_N})-O(1)
              \le \sum_{i\le N}P_i
              \le 2\ln(1/g_{j_N})+O(1).                              \tag{6}
~~~

All constants may depend on the fixed cap. The [ordinary minimum comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) identifies positivity of the limiting height minimum with uniform growth. This and (6) prove the first equivalence in (2). Nonnegativity gives the Abel equivalence by monotone convergence. The substantive converse in (6) is the lower bound on partial sums. No assumption that the height minimum decreases smoothly is needed.

## An exact identity with one collision at larger primes

Change the prime bit length and order cutoff to $N^2$ for a word of length $N$. Denote the minimum log count per site by $s(N)$. In this paragraph take arbitrary large $m$, prime $q>m$ and $N=qm$, independently of (1). Let $s_{\rm col}(N,q)$ be the corresponding minimum subject to **just one** collision between two different binary sums on the marked progression $0,q,\ldots,(m-1)q$. Here collision means that the words differ and the values agree.

Then, uniformly in these primes $q$,

~~~math
                      \boxed{s_{\rm col}(qm,q)=s(m).}                 \tag{7}
~~~

In fact every full binary collision at every eligible pair passing this one test splits on every class modulo $q$.

For the proof use the [exact word partition comparison](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence), which applies to ordinary support as well. For any pair passing the test a monic irreducible factor of the trimmed collision polynomial gives a nontorsion unit $\beta$ with the same full partition. Indeed its degree is below $N$, a torsion factor is excluded by the order cutoff, and its measure is at most $\sqrt N$. Thus a nonzero native binary difference has log absolute norm $O(N\ln N)<\ln p$. In particular $\alpha=\beta^q$ has degree below $m$ and log measure at most $(\ln m)/2$ by the marked collision.

The relative degree $e$ of $\beta$ over $\mathbb Q(\alpha)$ equals $q$. Otherwise the norm $\nu$ satisfies $\nu^q=\alpha^e$ with $\gcd(e,q)=1$. Write $ae+bq=1$. The unit $\nu^a\alpha^b$ is a $q$-th root of $\alpha$ in $\mathbb Q(\alpha)$, of degree below $m$ and log measure at most $(\ln m)/(2q)$. This contradicts the lower bound $\gg (\ln m)^{-3}$ at that degree since $q>m$.

Hence the full partition is the product of $q$ copies of the length-$`m`$ partition at $\alpha$. Its log count per site is at least $s(m)$ by the exact comparison. Conversely take a native minimizing unit at $m$. It has a collision for all sufficiently large $m$ since the golden ratio already has one. Any $q$-th root has degree below $N$ and log measure at most $(\ln m)/2$, and the same norm argument gives relative degree $q$. The [prime estimate with trivial extension](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) gives a reduction at an $N^2$-bit prime. The log discriminant is $O(N\ln N)$, and the norms for powers through $N^2$ require a little care if using the crude bound on the measure. In fact a native ordinary minimizer has log measure below $0.4$ by the [collision estimate used in the exact comparison](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence), since its entropy per bit is at most its log support per bit, eventually below $0.17$. The root has the same log measure. Thus for $1\le l<N^2$ the norm of its $l$-th power minus one has log at most $N\ln2+0.4N^2<\ln p$. This gives the order cutoff and proves (7).

In particular let $N_i=q_i N_{i-1}$ with any prime $q_i>N_{i-1}$. Then for any sufficiently late starting index $a$,

~~~math
       \sum_{i=a+1}^{b}\ln\frac{s_{\rm col}(N_i,q_i)}{s(N_i)}
                         =\ln\frac{s(N_a)}{s(N_b)}.                   \tag{8}
~~~

All summands are nonnegative. The native minimum $s(N)$ tends to the infimum over all lengths by concatenating a fixed minimizing word and bounding the last incomplete block. Hence (8) gives the same bounded partial sum and Abel criteria, now with equality at every endpoint. The single-collision assertion here uses the enlarged prime size. The tests in (1)–(6) retain the original size.
