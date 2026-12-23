# How the first word controls the entropy of all its copies

## A quantitative inverse estimate

Let $`Y=\sum_{i=1}^n(1+X_i)a_i/2`$ mean the sum of the selected $`a_i`$ in any abelian group, with independent uniform signs $`X_i`$. Let $`L_s`$ be the entropy in nats of a sum of $s$ independent copies of $Y$. All the statistics on the right below use just the **original** word. Write

~~~math
 \begin{aligned}
 I&=-\ln\Pr(Y=y)\big|_{y=Y},&
 V&=\mathop{\mathrm{Var}}I,&
 V_2&=\sum_{i\lt j}(\mathbb E[I X_i X_j])^2,
 \\ b_i&=\mathbb E[X_i\mid Y],&
 u_i&=\mathbb E\phi(b_i),&
 B_i&=\mathbb E\phi(b_i)^2,
 \\ \phi(t)&=\tfrac12\big((1+t)\ln(1+t)+(1-t)\ln(1-t)\big),&
 C_i&=\frac{B_i}{1+\ln(B_i/u_i^2)} .
 \end{aligned}
~~~

Take $0\ln0=0$ and $`C_i=0`$ at $`u_i=0`$. All estimates involving division by a vanishing moment are interpreted by continuity, with a zero contribution. Here $`u_i`$ is the mutual information of a bit and the sum. We have $`u_i^2\le B_i\le(\ln2)u_i`$ and $t^2/2\le\phi(t)\le(\ln2)t^2$. Thus $`B_i`$ is comparable to the fourth moment of the posterior mean.

**Theorem.** For integers $K\ge2$, with absolute constants,

~~~math
 \boxed{\begin{aligned}
 L_2-L_1 &\ll V+\sum_i C_i,
 \\ L_K-L_1 &\ll V+\sum_i C_i+
                   \left(V_2+\sum_i B_i^{4/3}\right)\ln K .
 \end{aligned}}                                                     \tag{1}
~~~

For example, with $`a_i=x^{i-1}`$ in a prime cycle, the first bound compares the entropy gain on adding a second random subset to the variance of the log multiplicity of an ordinary subset sum. The variance enters with an absolute coefficient even if it is concentrated on Walsh terms involving very many bits.

For powers $`a_i=\alpha^{i-1}`$ of a fixed nontorsion algebraic unit, write

~~~math
 H=\ln M(\alpha),\quad h=\lim_n L_1/n,\quad
 v=\lim_n V/n,\quad w=\lim_n V_2/n .
~~~

Write $U,B$ for the respective limits of $`u_i,B_i`$ as both ends recede. For $`0<H\le\ln2`$ and $U>0$ we get

~~~math
 \boxed{\displaystyle
     H-h\ll v+w\ln(1+H\ln(1/U))
                    +\frac{B}{1+\ln(B/U^2)} .}                      \tag{2}
~~~

If $U=0$ then $h=H$. Only the contribution from pairs of sites has a growing coefficient in (2). At a given $U$ the last term is largest when $B$ is largest. In particular it is always $O(U/(1+\ln(1/U)))$.

## Integrating over the positions of the extra bits

The [swap identity (4) and the cube inequality (7)](variance-and-the-information-in-several-superposed-words.md#subtracting-two-signs) will be used with different numbers of copies at different sites. Write

~~~math
 d(t)=\tfrac12\big((1+t)\ln(1+t)-(1-t)\ln(1-t)\big),\qquad
 g_i=b_i-d(b_i),\qquad f_i=\phi(b_i).
~~~

In particular $`|g_i|\le f_i`$. For a vector of copy counts $`k_j\ge1`$ with $`k_i\ge2`$, let $T$ be the sum over all these bits. Unmarked variables use the first word. Set $`\zeta=X_i^{(2)}`$ and

~~~math
      q=\|\mathbb E[X_i\mid T]\|_2^2,\qquad
      F=\mathbb E[X_i\mid T]/\sqrt q .
~~~

We can skip terms with $q=0$. Conditional on the counts, the identity is

~~~math
       \sqrt q=\mathbb E[I(X_i-\zeta)F]
                    +\mathbb E[g_i F]+\mathbb E[\zeta f_i F].        \tag{3}
~~~

Indeed $`I=I_{-i}+\ln(1+X_i b_i)`$ where $`I_{-i}`$ is the information of the first word after removing bit $i$. Swap $`X_i`$ and $\zeta$ to cancel the $`I_{-i}`$ contribution. Condition on $Y$ and all extra bits for the logarithm. Its conditional mean is $`f_i`$ and the mean after multiplication by $`X_i`$ is $`d(b_i)`$.

For each $i$ take $`k_i=2`$ and independently take $`k_j=1+\mathop{\mathrm{Bernoulli}}(\theta)`$ at $j\ne i$. Denote averaging over these choices by $`\mathbb E_\theta`$. We have

~~~math
     L_2-L_1=\int_0^1\sum_i \mathbb E_\theta
                     \mathsf I(\zeta;T)\,d\theta
         \le(\ln2)\int_0^1\sum_i\mathbb E_\theta q\,d\theta .         \tag{4}
~~~

To see the equality, take the expected entropy for independent duplication probabilities $`\theta_j`$ at all sites, computing entropy for each fixed mask before averaging. This is multilinear in the probabilities. Differentiate along the diagonal. The $i$-th partial derivative is the expected entropy change on adding the extra bit at $i$, which equals its information in the new sum by independence and translation. Integrate from zero to one. The inequality uses exchangeability and the upper bound on $\phi$.

Use Walsh coefficients $`\widehat I(A)=\mathbb E[I\prod_{j\in A}X_j]`$. Let $`\lambda=1-\theta/2=\mathbb E_\theta[1/k_j]`$ at $j\ne i$. When pairing with $F$ we may project onto functions symmetric in the copies at each site. In the first term of (3) monomials not using $i$ cancel. For $A\ni i$ the projected multiplier of $\widehat I(A)$ is

~~~math
      (1-X_i\zeta)\prod_{j\in A\setminus\{i\}}
                           \left(\frac1{k_j}\sum_{a=1}^{k_j}X_j^{(a)}\right)
~~~

where the product is over the site averages. These tests are mutually orthogonal. Using $`\|F\|_2=1`$ gives

~~~math
     \mathbb E_\theta|\mathbb E[I(X_i-\zeta)F]|^2
           \le 2\sum_{A\ni i}\widehat I(A)^2\lambda^{|A|-1}.
~~~

Now $`\int_0^1(1-\theta/2)^{m-1}d\theta=2(1-2^{-m})/m`$ for $m\ge1$. Summing over $i$ cancels the denominator exactly. The integrated sum is at most $4V$.

For a first-word function $f$, its symmetrization has expected squared norm at most $`\sum_A\lambda^{|A|}\widehat f(A)^2`$, since the factor at $i$ is $1/2\le\lambda$ when present. For $\zeta f$ this bound holds with a factor two. Indeed a monomial omitting $i$ gains a factor $1/2$ in squared norm, and one using $i$ gives $`X_i\zeta`$ there, of squared norm one. The two families remain orthogonal. By the cube inequality the sum is at most $`\|f\|_{1+\lambda}^2`$. For $`f=g_i`$ or $`f=f_i`$, interpolation between the first and second moments gives

~~~math
    \|f\|_{1+\lambda}^2
      \le B_i(u_i^2/B_i)^{(1-\lambda)/(1+\lambda)}
      \le B_i\exp\big(-(\theta/4)\ln(B_i/u_i^2)\big).
~~~

This integrates to at most $`5C_i`$. Squaring (3), using the three squared bounds in (4), proves the first assertion of (1).

## The later gains

For $s\ge2$ take all $`k_j=s`$ and denote $q$ in (3) by $`q_{i,s}`$. We use

~~~math
         L_{s+1}-L_s\le(\ln2)\sum_i q_{i,s}.
~~~

Indeed add the new bits in any order. At each addition the sum contains $s$ whole words including the new bit, by swapping that bit with one of the old bits at the same site. All further bits give independent noise. Apply data processing to the information of the new bit.

The same projection of the first term in (3), now at uniform counts, gives

~~~math
   \sum_i |\mathbb E[I(X_i-\zeta)F]|^2
       \le 2\sum_{A\ne\varnothing}|A|s^{1-|A|}\widehat I(A)^2
       \le \frac{4V_2}{s}+\frac{8V}{s^3},
~~~

where $F,\zeta$ are chosen separately at each site. Only even $`|A|`$ occur because complementing all bits preserves $I$. For $m\ge4$ one has $ms^{4-m}\le4$.

Move the constant part of $`f_i`$ to the left in (3), giving $`(1-u_i)\sqrt{q_{i,s}}`$ there by symmetry. This coefficient is at least $1-\ln2$. The centered function $`f_i-u_i`$ is even, so its Walsh degrees are at least two. By [projection formula (6)](variance-and-the-information-in-several-superposed-words.md#the-two-error-terms),

~~~math
     |\mathbb E[\zeta(f_i-u_i)F]|^2
        \le \frac{4}{s^3}
                  \sum_{A\ne\varnothing}\widehat f_i(A)^2
        \le \frac{4B_i}{s^3}.
~~~

We need the sharper summable bound with $`C_i`$ in place of $`B_i`$. In the displayed sum keep the factor $`s^{2-|A|}\le 4\cdot 2^{-|A|}`$ in each term. The cube inequality controls the result by a constant times

~~~math
      s^{-3}\|f_i\|_{3/2}^2
         \le s^{-3} B_i(u_i^2/B_i)^{1/3}\ll s^{-3} C_i .
~~~

For $`g_i`$ all degrees are odd. In addition $`|t-d(t)|\ll|t|^3`$ on $[-1,1]$ by Taylor expansion at zero and continuity. Therefore

~~~math
   |\mathbb E[g_i F]|^2
       \le\sum_{A\ne\varnothing}s^{-|A|}\widehat g_i(A)^2
       \le\frac2s\|g_i\|_{3/2}^2
       \ll \frac1s\left(\mathbb E|b_i|^{9/2}\right)^{4/3}
       \ll \frac{B_i^{4/3}}s .
~~~

Square (3) with the constant moved and sum $`2\le s<K`$. This proves (1).

## Passing to algebraic powers

The [interior limit and exact Walsh formula (10)](variance-and-the-information-in-several-superposed-words.md#the-exact-walsh-formula-at-an-interior-site) give the asserted limits, including $B$ by bounded continuity. Because $`0\le C_i\le B_i\le u_i`$, the mean of the $`C_i`$ also tends to the formula with $U,B$, interpreted as zero at $U=0$. Divide (1) by $n$ and pass to the limit for each fixed $K$. For $`h_K=\lim_n L_K/n`$, the [Gaussian bound (9)](variance-and-the-information-in-several-superposed-words.md#summing-the-gains) gives

~~~math
              0\le H-h_K\ll \exp(-\pi^2 K/(20H)),\qquad K\ge3 .
~~~

If $U=0$ use $v\le U$ and let $K$ tend to infinity. Otherwise take $K=\lceil 3+5H\ln(1/U)\rceil$. The Gaussian error is $O(U^2)$, at most a constant times $B/(1+\ln(B/U^2))$ by $1+\ln t\le t$ at $t\ge1$. Also

~~~math
       B^{1/3}\ln K\, (1+\ln(B/U^2))
           \ll U^{1/3}(1+\ln(1/U))^2\ll1.
~~~

This absorbs the remaining error in (1). Since $w\le v$, we get (2).
