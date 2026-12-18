# The exact binary target rate at nearly exponential doubling

Let $W_j(x)=\sum_{i<j}B_ix^i$ in $\mathbb F_p$, starting at $i=0$ with independent fair bits. Put $h=\inf_\alpha\ln M(\alpha)$ over nontorsion algebraic units. Fix any set of relative natural density one among the primes. Minimize $|A|$ over primes in this set and data satisfying

~~~math
     2^{j-1}\lt p<2^j,\quad \mathrm{ord}_p(x)\ge j^2,\quad
     |A+A|\le K_j|A|,\quad \Pr(W_j(x)\in A)\ge\rho_j .
~~~

Write $L_j$ for the minimum. All logarithms below are natural unless a base is indicated. If $K_j\to\infty$, $0<\rho_j\le1$ and

~~~math
   V_j=1+\ln(1/\rho_j)+\ln(3K_j)\ln\ln(3K_j)=o(j/\ln j),
                                                               \tag{1}
~~~

then $L_j$ exists for every sufficiently large $j$ and $\ln L_j/j\to h$. In particular one can use $K_j=\exp(j^{1-\epsilon})$ for **every fixed** $0<\epsilon<1$, with either $\rho_j=1/j$ or full word coverage $\rho_j=1$. This identifies the limiting exponent. A proof that it is positive still requires a lower estimate for these finite targets. [Exact-rate theorem with Sanders's cover and the matching upper bound](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md)

The lower estimate $\ln|A|\ge jh-o(j)$ under (1) holds at every prime with $j\le\lceil\log_2p\rceil$ and order at least $j$. At order at least $j^2$ and intermediate widths it holds under the weaker pair of conditions

~~~math
                   V_j=o(j),\qquad
                V_j\ln(j\ln p)=o(\ln p).                                \tag{2}
~~~

For example, if $\ln p\ge j\ln j$, the first condition in (2) implies the second by monotonicity of $u/\ln(ju)$ on this range. Thus $\ln K_j=o(j/\ln j)$ suffices there when $\rho_j=1/j$. Under (1) the second condition holds uniformly for $\ln p\ge(j-1)\ln2$ by the same monotonicity.

## Convex progressions and sums of many copies

The structural input is Theorem 1.4 of Rushil Raghavan's *Improved Bounds for the Freiman-Ruzsa Theorem*, arXiv:2512.11217v2, revised 26 February 2026. Applied in a finite abelian group, it covers $A$ by at most $e^f$ translates of a convex coset progression of dimension at most $f$ and cardinality at most $e^f|A|$, with $f=C\ln(3K_j)\ln\ln(3K_j)$ for an absolute $C$. This precise logarithmic bound occurs in the theorem statement of the preprint. [Theorem 1.4](https://arxiv.org/pdf/2512.11217v2#page=2) · [Definition 2.6](https://arxiv.org/pdf/2512.11217v2#page=6)

It suffices to treat $\ln|A|\le j/4$, since the degree-ten benchmark gives $h<1/4$. Then $e^f|A|<p$ at all sufficiently large $j$, so the subgroup in the convex coset progression is trivial. Write the progression as $P=\phi(Q\cap\mathbb Z^d)$, where $Q\subset\mathbb R^d$ is an origin-symmetric convex body and $\phi$ is an additive homomorphism. Some translate of $P$ has hit probability at least $\eta=\rho_j e^{-f}$. Choose a maximal sublist of the $j$ powers whose distinct binary sums have pairwise differences outside $P-P$. Its length $s$ satisfies $2^{-s}\ge\eta$ by freezing the remaining bits. By maximality each power belongs to $S=D+P-P$, where $D$ consists of signed sums of the selected powers with coefficients $0,\pm1$. Put $v=s+d+1=O(V_j)$.

For each integer $m\ge1$ the actual image sizes satisfy

~~~math
               |mS|\le (2m+1)^s(4m+1)^d|P| .                           \tag{3}
~~~

Indeed centers in $2mQ\cap\mathbb Z^d$ separated by differences outside $Q$ have disjoint interiors of their translates of $Q/2$. By volume their number is at most $(4m+1)^d$. A maximal collection covers $2mQ\cap\mathbb Z^d$ by its translates of $Q\cap\mathbb Z^d$. Apply $\phi$ and use $m(P-P)\subseteq\phi(2mQ\cap\mathbb Z^d)$. Coefficients on the $s$ remaining generators range from $-m$ to $m$. This proves (3) even when arbitrarily many lattice points have the same image.

## A common small phase and the collision bound

Take $m=\lfloor\exp(\ln p/(10v))\rfloor$. Under (2), $\ln m\gg\ln(j\ln p)$ with the ratio tending to infinity. Formula (3) gives $|mS|<p/2$ eventually since $\ln|P|\le j/4+f$ and $v=o(j)$. Take $b=\lfloor m/j\rfloor$ independent fair bits at each of the original $j$ powers. Their sum lies in $mS$ because $0\in S$. Its collision probability exceeds $2/p$. Parseval therefore gives a nonzero $\lambda\in\mathbb F_p$ for which

~~~math
      \prod_{i\lt j}|\cos(\pi\lambda x^i/p)|^{2b}\ge 1/p .
~~~

Using $|\cos(\pi t)|\le\exp(-2\lVert t\rVert_{\mathbb R/\mathbb Z}^2)$ shows that all centered integer readings $y_i\equiv\lambda x^i\pmod p$ satisfy

~~~math
        \frac{\max_i |y_i|}{p}
             \le \sqrt{\frac{\ln p}{4b}}
             \le \exp[-\ln p/(40v)]                                  \tag{4}
~~~

for all sufficiently large $j$. This estimate uses $\ln p$ in the exponential even when $j/\ln p$ tends to zero.

Apply the prefix lifting argument with $a=\lceil120v\rceil$ and $\ell=j-3a$. Indeed the $(a+1)$-row Hankel minors are divisible by $p^a$ and bounded using (4) by $(a+1)!p^{a+1}\exp[-(a+1)\ln p/(40v)]<p^a$, since $a\ln(2a)=o(\ln p)$. The resulting rational recurrence agrees with at least $j-a$ consecutive readings. For every fixed integer $R\ge1$, all modular relations of width $\ell$ and coefficient magnitudes at most $R$ annihilate the extended sequence: on $a$ initial shifts their readings are multiples of $p$ of magnitude at most $Rj\max_i|y_i|<p$. A nonzero signed relation exists since $|A|2^{-\ell}<\rho_j$. A marked irreducible factor of the least annihilator thus supplies a monic unit polynomial of degree at most $a$ dividing every such relation. Its roots are nontorsion: a cyclotomic conductor $t$ is at least the order of $x$, and $\varphi(t)\ge t/(1+\log_2 t)$. This exceeds $a$ eventually for order at least $j$ under (1), and for order at least $j^2$ under (2). [Hankel recurrence, integral factor, and prefix lifting](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#lifting-a-nearly-full-prefix-at-the-same-prime)

The sum of $R$ independent full words hits $RA$ with probability at least $\rho_j^R$, and $|RA|\le K_j^R|A|$ by Plünnecke's inequality. Its collision probability is at least $\rho_j^{2R}/(K_j^R|A|)$ by Cauchy–Schwarz. Convolution with independent tail digits only decreases collision probability. The lifted prefix and the native binomial collision bound therefore give

~~~math
   \ln|A|\ge -\ell\ln B_R(e^{2h}-1)
                     -R\ln K_j-2R\ln(1/\rho_j),\qquad
   B_R(u)=4^{-R}\sum_{k=-R}^R\binom{2R}{R+k}e^{-u k^2/(R+1)} .
~~~

First let $j\to\infty$ with $R$ fixed and use $\ell/j\to1$. Then let $R\to\infty$ and use $B_R(u)\to(1+u)^{-1/2}$. This gives the asserted lower bound. The matching construction in each natural prime dyad uses full-coverage targets of doubling at most $5^d$ for each fixed native degree $d$, so it applies whenever $K_j\to\infty$. [Binomial collision estimate](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md) · [Full-coverage targets at splitting primes](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#matching-upper-bound-at-every-sufficiently-large-width)
