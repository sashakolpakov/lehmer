# Variance and the information in several superposed words

## From a single word to every larger number of copies

Fix a nontorsion algebraic unit $\alpha$ and write $H=\ln M(\alpha)$. For a binary word of length $n$ let

~~~math
   Y=\sum_{j=0}^{n-1}\epsilon_j\alpha^j,\quad
   I=-\ln\Pr(Y=y)\big|_{y=Y},\quad
   u_i=\mathsf I(\epsilon_i;Y),\quad
   U=\lim_n\frac1n\sum_i u_i,\quad
   v=\lim_n\frac1n\mathop{\mathrm{Var}}I .
~~~

The bits are independent and fair. Entropy and information use nats. Write $Y^{[s]}$ for a sum of $s$ independent copies of $Y$ and put

~~~math
         h_s=\lim_n \mathsf H(Y^{[s]})/n .
~~~

Here $s$ counts words added at the same positions. In particular the bases of all words equal $\alpha$. These limits exist by [the variance and interior information limits](a-single-frequency-lower-bound-on-the-variance-of-representation-counts.md#all-powers-of-a-fixed-unit) and subadditivity. We have $0\le v\le U\le\ln2$.

**Theorem.** The entropy gains at every $s\ge2$ satisfy

~~~math
 \boxed{\displaystyle
  0\le h_{s+1}-h_s\le
       \frac{\ln2}{s}\big(8v+24U^{\gamma_s}\big),
      \qquad \gamma_2=\frac43,\quad
             \gamma_s=\frac32\quad(s\ge3).}                          \tag{1}
~~~

In particular, at $`0<H\le\ln2`$ there is an absolute bound

~~~math
      \boxed{\displaystyle
           H-h_2\ll v\big(1+\ln(1+H\ln(1/U))\big)+U^{4/3}.}           \tag{2}
~~~

When $U=0$ take the right side to be zero. No degree or signature enters the constants. Equivalently a shortfall of the two-word rate from $H$ larger than a sufficiently large multiple of $U^{4/3}$ gives a lower bound for the variance per bit of the **one-word** information. The estimate does not control the first gain $`h_2-h_1`$.

The key is a test that subtracts two signs at the same site in different copies. Its cost in the original word is paid by the variance. Two error terms can be estimated using the symmetry under permutations of the signs at each site.

## A finite inequality in any abelian group

Now allow $`Y=\sum_{j<n}\epsilon_j a_j`$ for any list of elements of an abelian group. Put $`X_i=2\epsilon_i-1`$ and $`b_i=\mathbb E[X_i\mid Y]`$. Use the Walsh basis $`X_A=\prod_{j\in A}X_j`$ and set

~~~math
      \widehat I(A)=\mathbb E[I X_A],\qquad
      V_i=\sum_{A\ni i}\frac{\widehat I(A)^2}{|A|}.
~~~

Thus $`\sum_i V_i=\mathop{\mathrm{Var}} I`$. Superscripts $(j)$ label independent words. For every site $i$ and $s\ge2$,

~~~math
  \boxed{\displaystyle
      s\left\|\mathbb E[X_i^{(1)}\mid Y^{[s]}]\right\|_2^2
                            \le 8V_i+24u_i^{\gamma_s}.}               \tag{3}
~~~

The left side is also the squared prediction norm of the normalized sum of the $s$ signs at site $i$, by permutation symmetry.

Use the two functions

~~~math
 \begin{aligned}
    \phi(b)&=\tfrac12\big((1+b)\ln(1+b)+(1-b)\ln(1-b)\big),
    \\ d(b)&=\tfrac12\big((1+b)\ln(1+b)-(1-b)\ln(1-b)\big)
 \end{aligned}
~~~

with $0\ln0=0$. We have $`u_i=\mathbb E\phi(b_i)`$, $`0\le\phi(b)\le(\ln2)b^2`$ and $`|b-d(b)|\le\phi(b)`$. The upper bound follows by expanding $\phi$ in even powers with nonnegative coefficients summing to $\ln2$. The last inequality follows from $`(1\pm b)\ln(1\pm b)\mp b\ge0`$.

### Subtracting two signs

Use the first word for all variables with no copy index, and put $`X'_i=X_i^{(2)}`$. Take any real $F$ determined by $Y^{[s]}$, with $\mathbb E F^2=1$. Set

~~~math
         G=\mathbb E[(X_i-X'_i)F\mid X^{(1)}].
~~~

On removing site $i$ from the first word, write $`I_{-i}`$ for the information of the remaining sum. By [Bayes' identity (4)](a-single-frequency-lower-bound-on-the-variance-of-representation-counts.md#splitting-the-variance-among-sites),

~~~math
       I=I_{-i}+\ln(1+X_i b_i).
~~~

The $`I_{-i}`$ term in $\mathbb E[IG]$ vanishes by exchanging $`X_i,X'_i`$. For the log term condition on the first reading and all other words. The conditional means of the log and of $`X_i`$ times the log are $`\phi(b_i)`$ and $`d(b_i)`$ respectively. Thus

~~~math
    \mathbb E[X_i F]=\mathbb E[I G]
       +\mathbb E[(b_i-d(b_i))F]
       +\mathbb E[\phi(b_i)X'_i F].                                  \tag{4}
~~~

In particular there is no loss in the coefficient of the original information.

### The variance term

The same exchange shows $\widehat G(A)=0$ for $i\notin A$. For $R$ not containing $i$,

~~~math
   \widehat G(\{i\}\cup R)=
                     \mathbb E[(1-X_i X'_i)X_R F].
~~~

The function $F$ is invariant under independent permutations of the $s$ copies at each site. To compute this inner product, average the test under these permutations. Each $`X_j`$ for $j\in R$ becomes the mean of $s$ independent signs, of squared norm $1/s$. The product $`X_iX'_i`$ becomes the mean of the $`\binom s2`$ distinct sign pairs at $i$, of squared norm $`1/\binom s2`$. The averaged tests for different $R$ are orthogonal, since they use different sets of centered factors off $i$. Their squared norms are $`(1+1/\binom s2)s^{-|R|}`$. Bessel's inequality and Cauchy therefore give

~~~math
      |\mathbb E[I G]|^2
         \le \left(1+\binom{s}{2}^{-1}\right)
              \sum_{R\not\ni i}s^{-|R|}\widehat I(\{i\}\cup R)^2
         \le 4 V_i/s.                                                 \tag{5}
~~~

Indeed $I$ is unchanged under simultaneous negation of all first-word signs, so only odd $`|R|\ge1`$ contribute. For $r\ge1$ and $s\ge2$ one has $(r+1)s^{1-r}\le2$.

### The two error terms

For a real function $g$ of the first word let $`\mathcal P_s g`$ be its average under the same independent permutations. For any Walsh monomial $`X_A`$ its average has squared norm $`s^{-|A|}`$, and these averages are orthogonal for distinct $A$. For $`X_A X'_i`$ the squared norm depends on whether $A$ contains $i$. Thus

~~~math
 \begin{aligned}
   \|\mathcal P_s g\|_2^2
      &=\sum_A s^{-|A|}\widehat g(A)^2,
   \\ \|\mathcal P_s(gX'_i)\|_2^2
      &=\sum_{A\not\ni i}s^{-1-|A|}\widehat g(A)^2
         +\sum_{A\ni i}\frac{s^{1-|A|}}{\binom s2}\widehat g(A)^2 .
 \end{aligned}                                                        \tag{6}
~~~

In the second equality orthogonality at $i$ separates the one-sign and two-sign averages.

We record the cube inequality used to bound these sums. At $`0<\rho\le1`$,

~~~math
           \sum_A\rho^{2|A|}\widehat g(A)^2
                         \le\|g\|_{1+\rho^2}^2 .                       \tag{7}
~~~

For completeness put $p=1+\rho^2$. In one variable it suffices to show

~~~math
          (a^2+(p-1)b^2)^{p/2}
                    \le \tfrac12(|a+b|^p+|a-b|^p).
~~~

Swapping $a,b$ if necessary to have $`|a|\ge|b|`$ can only increase the left side. Scale to $a=1$ unless both vanish. The even terms of the binomial expansion on the right are nonnegative and the first two sum to $`1+p(p-1)b^2/2`$, an upper bound on the left by concavity. Use continuity at the endpoints. This proves contraction from $L^p$ to $L^2$ for the map $`a+bX\mapsto a+\rho bX`$. Its tensor powers are contractions between the same norms by Minkowski's inequality. Indeed apply the map in one coordinate $x$, then in the remaining coordinates $y$ by induction. The norm after the second step is bounded by the mixed norm $`L^2_x(L^p_y)`$ after the first step, which is at most $`L^p_y(L^2_x)`$ since $p\le2$. The first step bounds this last norm by the input $L^p$ norm. Parseval proves (7).

Put $q=2$ for $s=2$ and $q=3$ for $s\ge3$, so $`\gamma_s=2/(1+1/q)`$. Either $`g=b_i-d(b_i)`$ or $`g=\phi(b_i)`$ satisfies $`|g|\le1`$ and $`\mathbb E|g|\le u_i`$. Thus

~~~math
                     \sum_A q^{-|A|}\widehat g(A)^2
                                  \le u_i^{\gamma_s}.                 \tag{8}
~~~

For $`g=b_i-d(b_i)`$ the constant coefficient vanishes by reflection of all signs. Multiplying the first equality in (6) by $s$ and using $`s^{1-|A|}\le q^{1-|A|}`$ on the remaining terms gives

~~~math
        s\|\mathcal P_s(b_i-d(b_i))\|_2^2
                                     \le q u_i^{\gamma_s}.
~~~

For $`g=\phi(b_i)`$ multiply the second equality in (6) by $s$. The first sum then uses weights no greater than $`q^{-|A|}`$. In the second the ratio to that weight is

~~~math
             \frac{s^{2-|A|}q^{|A|}}{\binom s2}
                     \le \frac{2q}{s-1}\qquad (|A|\ge1).
~~~

This gives $`s\|\mathcal P_s(\phi(b_i)X'_i)\|_2^2\le 4u_i^{\gamma_s}`$ at $s=2$ and at most $`3u_i^{\gamma_s}`$ for $s\ge3$. In (4) both error terms pair with the invariant $F$, so we may replace their factors by the permutation averages. By (5) and Cauchy,

~~~math
         \sqrt{s}\,|\mathbb E[X_i F]|
                     \le 2\sqrt{V_i}+2\sqrt3\,u_i^{\gamma_s/2}.
~~~

This uses $\sqrt2+2\le2\sqrt3$ at $s=2$. Square using $(a+b)^2\le2a^2+2b^2$ and take the supremum over $F$ to prove (3).

## Summing the gains

Adding the next word one bit at a time bounds the gain by

~~~math
     \mathsf H(Y^{[s+1]})-\mathsf H(Y^{[s]})
       \le(\ln2)\sum_i\left\|\mathbb E[X_i^{(1)}
                                            \mid Y^{[s]}]\right\|_2^2 .
~~~

Indeed the entropy gain at each bit equals its mutual information in the resulting sum. Keep the new bit, all positions other than its site in one old word, and the other $s-1$ old words. These form $s$ complete independent words containing the bit. The discarded terms are independent noise, so data processing gives the upper bound using $\phi(b)\le(\ln2)b^2$. This is the [copy comparison (4)](../2026-12-21/the-entropy-deficit-and-the-spectrum-of-individual-bit-predictions.md#proof-of-the-information-bounds).

For powers of $\alpha$ the $`u_i`$ converge to $U$ when the distances to both ends tend to infinity, by monotonicity on extending the word at either end. Thus $`n^{-1}\sum_i u_i^{\gamma_s}\to U^{\gamma_s}`$. Divide the entropy gain bound by $n$, use (3) and pass to the limit to prove (1).

At $`0<H\le\ln2`$, the [truncated Gaussian estimates (5) and (6)](../2026-12-21/the-entropy-deficit-and-the-spectrum-of-individual-bit-predictions.md#a-shortfall-on-one-word-controls-every-position) imply for $t\ge3$

~~~math
           0\le H-h_t
               \le \frac{4e^{-z/4}}{\sqrt{\pi z}},
           \qquad z=\frac{\pi^2t}{e^{2H}-1}\ge\frac{\pi^2t}{5H}.       \tag{9}
~~~

Here $e^{2H}-1\le5H$ by convexity on this interval and $z\ge4$. If $U=0$ then $v=0$ and (1) and (9) give $`h_2=H`$. Otherwise take

~~~math
                   t=\left\lceil3+4H\ln(1/U)\right\rceil .
~~~

The error in (9) is $O(U^{4/3})$ since $\pi^2/5>4/3$. Summing (1) through $t-1$ gives

~~~math
         H-h_2\ll U^{4/3}+(v+U^{3/2})(1+\ln t).
~~~

Finally $`1+\ln t\ll 1+\ln(1+H\ln(1/U))`$ and $`U^{1/6}(1+\ln t)`$ is bounded by an absolute constant. This proves (2).

## The exact Walsh formula at an interior site

The logarithm from (4) also gives the variance rate itself. Use a two-sided tape with sites in $\mathbb Z$. As in the [two-sided information field](positive-information-variance-from-a-bilateral-character.md#what-the-variance-controls-on-a-fixed-block), put

~~~math
   \mathcal G=\bigcap_{l\ge1}
      \sigma\left(\sum_{j=-l}^l\epsilon_j\alpha^j,\,
                  \epsilon_j:|j|>l\right),
   \qquad m_i=\mathbb E[X_i\mid\mathcal G],\qquad
   \ell_i=\ln(1+X_i m_i).
~~~

Complete the fields by null sets. Here $`\ell_i`$ is the log of twice the posterior probability of the actual sign, finite almost surely. For finite $`R\subset\mathbb Z\setminus\{0\}`$ write $`g_R=\mathbb E[X_0\ell_0 X_R]`$. Then

~~~math
     \boxed{\displaystyle
            v=\sum_R\frac{|g_R|^2}{1+|R|},\qquad
            v_2:=\frac12\sum_{j\ne0}|g_{\{j\}}|^2
             =\lim_{n\to\infty}\frac1n
                  \sum_{0\le i\lt j\lt n}|\widehat I(\{i,j\})|^2 .}        \tag{10}
~~~

Only odd cardinalities of $R$ contribute, by sign symmetry. In particular $`v_2\le v`$.

To prove this, center any finite word about the site of interest, so the site becomes zero. Extend the tape on both sides. Let $b$ be the posterior sign mean at zero given the finite reading, and $`\ell=\ln(1+X_0 b)`$. Disclosing exterior signs leaves $b$ unchanged by independence. As the distances to both ends tend to infinity, $`b\to m_0`$ in $L^2$ by reverse martingale convergence, uniformly once the interval contains a long centered window by nesting of the projections.

The realized log posterior converges in $L^2$ as well. Indeed, given the observation, the probability of seeing a sign whose posterior is at most $e^{-t}$ is at most $2e^{-t}$. This gives a uniform exponential bound on the lower tail of $\ell$, while $\ell\le\ln2$. The same argument applies to the limiting posterior. Hence convergence in probability of $\ell$ to $`\ell_0`$ gives convergence in $L^2$. We also have $`U=\mathbb E\phi(m_0)`$.

For finite words every coefficient of $I$ at a set containing zero is the corresponding coefficient of $\ell$, since the information after deleting site zero is determined by the other signs. Thus $`V_i`$ at the original site is the sum on the right in (10) with $\ell$ in place of $`\ell_0`$, extending finite coefficient lists by zero. Walsh expansion on the full tape follows by density of finite cylinder functions. Parseval gives convergence of those coefficient lists in $\ell^2$, so the weighted sums converge, as do their restrictions to $`|R|=1`$. The row sums are uniformly bounded by the second moments of $\ell$. Averaging over sites therefore gives (10), counting each two-site coefficient with weight $1/2$ from either end.

There is a refinement of (2) in which the logarithmic loss applies only to $`v_2`$. In (5), retain the $`|R|=1`$ terms separately and use $`(r+1)s^{-r}\le 4s^{-3}`$ for odd $r\ge3$ and $s\ge2$. With $`V_{i,2}=\tfrac12\sum_{j\ne i}|\widehat I(\{i,j\})|^2`$, this gives

~~~math
        |\mathbb E[I G]|^2
               \le 4V_{i,2}/s+8V_i/s^3 .
~~~

Repeating the square and sum bounds for (1) gives
$`h_{s+1}-h_s\ll v_2/s+v/s^3+U^{\gamma_s}/s`$.
With the same $t$ as in (9) we obtain, for $`0<H\le\ln2`$ and $U>0$,

~~~math
          H-h_2\ll v+v_2\ln(1+H\ln(1/U))+U^{4/3}.                    \tag{11}
~~~

## Comparing the quadratic part with the spectrum of the predictions

Let $p(z)$ be the [prediction symbol](../2026-12-21/the-entropy-deficit-and-the-spectrum-of-individual-bit-predictions.md#the-prediction-symbol-and-the-abel-limit) on the circle with Haar probability $dz$. Its Fourier coefficients are $`P_j=\mathbb E[m_0m_j]=\mathbb E[m_0 X_j]`$. Indeed the translated matrix of these coefficients is a positive contraction on $\ell^2(\mathbb Z)$, by contraction of conditional expectation on linear combinations of signs. Translation invariance makes it multiplication by a function $0\le p\le1$ in Fourier coordinates.

The difference between the quadratic contribution to (10) and this spectrum satisfies

~~~math
        \boxed{\displaystyle
       \left|\left(\int p(z)^2\,dz\right)^{1/2}-\sqrt{2v_2}\right|
                   \ll U\sqrt{\ln(e/U)}.}                             \tag{12}
~~~

Use zero at $U=0$. In particular for $`0<\delta\le1`$,

~~~math
       |\{z:p(z)\ge\delta\}|
             \ll \delta^{-2}\big(v+U^2\ln(e/U)\big).
~~~

To see (12), use the nonnegative variable $`r=X_0m_0-\ell_0`$. We have

~~~math
    \mathbb E r=\mathbb E m_0^2-U\le U,\qquad
    \mathbb E r^2\le 8U .
~~~

In fact $\phi(b)\ge b^2/2$, and the [binary log moment calculation (6)](a-single-frequency-lower-bound-on-the-variance-of-representation-counts.md#splitting-the-variance-among-sites) gives $`\mathbb E\ell_0^2\le 2U`$. For $j\ne0$ we have

~~~math
                 P_j-g_{\{j\}}=\mathbb E[X_0 X_j r].
~~~

Assume $U>0$, since otherwise $`m_0=0`$ almost surely. For real finitely supported weights on $j\ne0$ with $`\sum_j t_j^2=1`$ put $`L=\sum_j t_j X_j`$ and $`b=\sqrt{2\ln(e/U)}`$. Independence and $\cosh x\le e^{x^2/2}$ give $`\Pr(|L|>y)\le2e^{-y^2/2}`$. By truncation and Cauchy,

~~~math
   |\mathbb E[X_0 r L]|
      \le bU+\sqrt{8U}\left(\mathbb E[L^2\mathbf1_{\{|L|>b\}}]\right)^{1/2}
      \le bU+\sqrt{16U(b^2+2)e^{-b^2/2}}
      \ll U\sqrt{\ln(e/U)} .
~~~

The second bound integrates the tail beyond $b$. Taking the supremum over the weights gives this bound on the $\ell^2$ norm of the off-diagonal differences. The omitted coefficient $`P_0`$ is at most $2U$. Parseval and the reverse triangle inequality now prove (12).
