# The iterated logarithm count at fixed exponent bounds

## The count for both tests

Use $I$ and $G$ from the [two counting tests](counting-slow-multipliers-at-logarithmic-exponent-bounds.md#a-criterion-with-just-three-exponent-choices). In brief, put $X=2^n$ and use primes $`X/2<p\le X`$. Our lists consist of $`x_i\in\mathbb F_p^\times`$ of order at least $n$ with

~~~math
        S_n(x_i)\le sn,\qquad
        S_n(x)=\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|.
~~~

The graph joining $i,j$ when $`x_i^u=x_j^v`$ for some $`1\le |u|,|v|\le n^8`$ must be connected. For $I$ we require distinct products on the exponent box $`\{0,\ldots,B\}^k`$ of a list of size $k$. For $G$ require that every $`z=\prod_i x_i^{c_i}`$ with $`|c_i|\le B`$ and at least two nonzero integer coefficients satisfy

~~~math
      S_n(z)\ge n(\ln 2-s),\qquad S_m(z)=m\ln 2,\qquad
      m=\lfloor n(\ln 2-s)/\ln 3\rfloor .
~~~

Take the $\lceil X/n^2\rceil$-th largest maximum size over these primes, allowing zero and padding by zeros. For fixed $B$ and large $n$, test $G$ implies $I$ by taking differences of exponent vectors.

Write $`\ln_j`$ for the $j$-fold natural logarithm. Define

~~~math
   U(x)=
   \begin{cases}
      1,&x\le 1,
      \\ xU(\ln x),&x>1 ,
   \end{cases}
   \qquad
   M_*(n)=\frac n{\ln n}\,U(\ln_3 n).
~~~

Thus the factor after $n/\ln n$ is the product of $`\ln_3 n,\ln_4 n,\ldots`$ through the last factor greater than one.

**Theorem.** For every sufficiently small fixed $`s>0`$ and every fixed integer $B\ge1$,

~~~math
                   G_{n,B}(s)\le I_{n,B}(s)\ll M_*(n).
                                                                         \tag{1}
~~~

If there exists a nontorsion algebraic unit $\beta$ with $`\ln M(\beta)<s`$, where $M$ denotes Mahler measure, then

~~~math
                    G_{n,B}(s)\gg_{s,B,\beta} M_*(n).                  \tag{2}
~~~

In particular both tests have the same order of growth under this hypothesis. The estimates give no equality of leading constants. A proof that $`G_{n,1}(s)=o(M_*(n))`$ for one fixed small $`s>0`$ would imply a uniform gap. This last bound remains open.

The main point is that the prime divisor argument can be repeated down to fixed size. The comparison below keeps the constants independent of the number of repetitions.

## A comparison for the recursion

At sufficiently large real arguments put

~~~math
    F_+(x)=U(x),\qquad F_-(x)=(1+4/x)U(x),\qquad
    m_\pm(T)=\frac T{\ln T}\,F_\pm(\ln_3 T).
~~~

Fix a sufficiently large constant $`T_0`$ and any fixed $`a>0`$. Write $q$ for a prime. As $T\to\infty$ we have

~~~math
 \begin{aligned}
    &\frac{\ln T}T\left(m_+(T)-
          \sum_{T/(a\ln T)\lt q\le T/T_0}m_+(T/q)\right)\longrightarrow +\infty,
    \\ &\frac{\ln T}T\left(
          \sum_{T/(a\ln T)\lt q\le T/T_0}m_-(T/q)-m_-(T)\right)\longrightarrow +\infty.
 \end{aligned}                                                        \tag{3}
~~~

To prove this, $U$ is continuous, locally absolutely continuous and increasing on $[1,\infty)$. Away from its discrete breakpoints,

~~~math
       U'(x)=U(\ln x)+U'(\ln x),\qquad
       U(x)/x\le U'(x)\le 2U(x)/x\qquad (x>1).
~~~

The upper estimate follows directly up to $e^e$, and then by induction using $\ln x\ge 2$. In particular $U(x)\ll x^2$ for $x\ge1$. For either choice $`F=F_\pm`$, the function $`F(\ln_3 t)/\ln t`$ is decreasing for $`t\ge T_0`$ by these bounds.

We use $`\sum_{q\le y}1/q=\ln_2 y+C+O(1/\ln y)`$. For completeness, counting prime powers in $\ln(\lfloor y\rfloor !)$ gives $`\sum_{q\le y}(\ln q)/q=\ln y+O(1)`$, since $`\sum_{q\le y}\ln q=O(y)`$ and $`\sum_q\sum_{j\ge2}(\ln q)/q^j`$ converges. Partial summation gives the asserted reciprocal sum. Apply it with the monotone bounded weight $`F(\ln_3(T/q))/\ln(T/q)`$ on the interval in (3). After multiplying by $\ln T$ the error is $O(1)$, since $\ln q\sim\ln T$ uniformly. Consequently, for $`y=\ln_3 T`$,

~~~math
   \begin{aligned}
    \frac{\ln T}T\sum_{T/(a\ln T)\lt q\le T/T_0}m_\pm(T/q)
       &=\int_{T_0}^{a\ln T}
            \frac{F(\ln_3 t)}{t\ln t}\frac{\ln T}{\ln(T/t)}\,dt+O(1)
       \\ &=\int_{\ln_2 T_0}^{y} F(\ln v)\,dv+O(1).
   \end{aligned}                                                       \tag{4}
~~~

Indeed the extra factor in the first integral is $`1+O(\ln_2 T/\ln T)`$, and after $`v=\ln_2 t`$ the upper endpoint is $`y+O(1/\ln_2 T)`$. The bound $F(x)\ll x^2$ for large $x$ suffices for both errors.

For large $x$, almost everywhere,

~~~math
 \begin{aligned}
   F_+'(x)-F_+(\ln x)&=U'(\ln x)\ge U(\ln x)/\ln x,
   \\ F_-(\ln x)-F_-'(x)
      &=\frac{4U(\ln x)}{\ln x}-(1+4/x)U'(\ln x)
        \ge U(\ln x)/\ln x .
 \end{aligned}
~~~

Integrating proves (3), since the lower bounds are at least one eventually. We also have $`m_\pm(T)\sim M_*(T)`$ and $`M_*(cT)\sim cM_*(T)`$ for any fixed $`c>0`$ by the derivative estimates.

## Dissociated rational numbers

Let $H(T,W)$ be the largest size of a list of rational numbers $u/h$ with integers $1\le h\le T$, $`1\le |u|\le W`$, for which a linear combination with coefficients in $`\{-1,0,1\}`$ can vanish only if all coefficients are zero. We use $W\ge1$ and $T\ge1$. Then

~~~math
         H(T,W)\ll \ln(2W)
          \begin{cases}
              1,&T\lt T_0,
              \\ m_+(T),&T\ge T_0.
          \end{cases}                                                 \tag{5}
~~~

Indeed, for a sublist of size $k$ whose denominators divide an integer $A$, the $2^k$ subset sums become distinct integers of magnitude at most $kWA$ on multiplication by $A$. Thus $k\ll\ln(2W)+\ln A$. This handles every bounded range of $T$ by taking the least common multiple through $T$.

For large $T$ first take all denominators with no prime factor above $T/\ln T$. The least common multiple of the relevant prime powers up to $T$ has logarithm $O(T/\ln T+\sqrt T\ln T)=O(T/\ln T)$ by the prime number theorem. Every other denominator has a unique prime factor $`q>T/\ln T`$, and in its group multiplication by $q$ preserves dissociation. We get

~~~math
      H(T,W)\le C\left(\frac T{\ln T}+\ln(2W)\right)
                       +\sum_{T/\ln T\lt q\le T} H(T/q,W).
~~~

The terms with $`T/q<T_0`$ cost $`O_{T_0}(\ln(2W)T/\ln T)`$. Use the first comparison in (3) with $a=1$ on the rest. More explicitly, for all sufficiently large $T$ its unnormalized difference is at least $T/\ln T$. Taking the implied constant in (5) large enough for the two error terms and for the remaining bounded range proves (5) by induction on $\lfloor T\rfloor$.

## Passing from the product box to rational numbers

It suffices to bound $I$ at $B=1$. Put $L=\ln n$. Use [the common line and the first prime divisor](counting-slow-multipliers-at-logarithmic-exponent-bounds.md#controlling-the-indices-for-one-large-prime-divisor) outside $o(X/n^2)$ exceptional primes. After discarding $O(n/L)$ indices we have a common algebraic unit $\alpha$ and lifts $`z_i`$ at one place, with

~~~math
     z_i^{q h_i}=\zeta_i\alpha^{u_i},\qquad
     q>n/L\text{ prime},\quad q\nmid p-1,\qquad
     d q h_i\le n/4,\qquad
     1\le |u_i|\le W,\quad \mathop{\rm ord}\zeta_i\le W,\quad W=C\ln^6(2d)
~~~

where $`\zeta_i`$ is a root of unity and $d$ is a positive integer common to the list. We may suppose the remaining list is nonempty, so $d\le L$ and $W=O(L)$. By (4) of the same proof, each group with the same $q$ has size $O(L)$. Indeed $`h_i\le L`$ and we can use the product of the least common multiples through $L$ and $W$ there. Write $A$ for this product, so $\ln A=O(L)$.

Within a group consider a nonzero signed relation $`\sum_i c_i u_i/h_i=0`$. Then

~~~math
                 \left(\prod_i z_i^{c_i}\right)^{qA}=1 .
~~~

After reduction the product has order dividing $A$, since $q\nmid p-1$. Take a maximal collection of relations with pairwise disjoint supports over all groups. If there are $b$ of them, use either the positive or the negative part of each relation to get $2^b$ binary vectors on the full list. Their products are distinct by $I$, and all ratios have order dividing $A$. Hence $2^b\le A$ by cyclicity. Removing all their supports costs $O(L^2)$ indices, and each remaining group is dissociated over the rationals by maximality.

Put $N=n/d$. We have $\ln N\sim L$ uniformly and $n/L\ge N/(2\ln N)$. By (5) the remaining count is at most

~~~math
   \sum_{N/(2\ln N)\lt q\le N} H(N/q,W)
        \ll \ln(2W)\, m_+(N)\ll M_*(n).
~~~

Here we used (3) at $a=2$ and the prime number theorem for $`N/q<T_0`$, then monotonicity of $U$ and the boundedness of $\ln(2W)/d$. This proves (1).

## A recursive construction with large reduced denominators

Fix $`0<c<1`$ and an arbitrarily large fixed integer $R$. For every sufficiently large real $T$ we construct a set $\mathcal H(T)$ of distinct integers in $[1,T]$ with

~~~math
 \begin{aligned}
      |\mathcal H(T)|&\gg_{B,c,R} m_-(T),
      \\ \sum_{\ell\mid h,\ \ell\ {\rm prime}}\frac1{\ell-1}
                      &\le 4/R\qquad(h\in\mathcal H(T)).
 \end{aligned}                                                        \tag{6}
~~~

Every prime factor will exceed $R$. In addition, for integers $`|b_h|\le B`$ with at least two nonzero terms, the rational number

~~~math
                  \sum_{h\in\mathcal H(T)} b_h/h                       \tag{7}
~~~

has reduced denominator strictly greater than $T/c$. The reduced denominator of zero is one.

Choose a sufficiently large fixed $`T_1>T_0`$. Use the singleton $`\{1\}`$ for $`T_0\le T\le T_1`$. Above $`T_1`$ set

~~~math
       \mathcal H(T)=
          \bigcup_{8T/\ln T\lt q\le T/T_0}
                        q\,\mathcal H(T/q).
~~~

Each inner argument $D=T/q$ is at most $(\ln T)/8$. The outer prime is larger than $R$ and larger than $D^2$ if $`T_1`$ is large enough. Thus it is the unique largest prime factor and the union is disjoint. The cardinality bound follows by induction from the second comparison in (3) at $a=1/8$, taking $`T_1`$ large enough for that comparison and the implied lower constant small enough on $`[T_0,T_1]`$. Along each branch, read from inside out, successive primes grow at least by squaring. Their reciprocal sum with denominators $\ell-1$ is therefore at most $4/R$ for $R\ge2$.

For each participating outer prime $q$, put

~~~math
     A_D=\mathop{\rm lcm}(1,\ldots,\lfloor D\rfloor),\qquad
     b_q'=A_D\sum_{h\in\mathcal H(D)} b_{qh}/h .
~~~

This integer is nonzero by induction when there are at least two terms, and trivially for a single term. Moreover $`|b_q'|\le BD A_D<q`$, since $`\ln A_D\le 2D`$ for $`D\ge T_0`$ by the prime number theorem. Thus the partial sum contributed to (7) by this group has $q$ in its reduced denominator. No other group has $q$ in its denominator. With two or more participating groups the denominator is at least $`(8T/\ln T)^2>T/c`$. With just one group there are at least two terms in its inner sum, so the denominator is greater than $qD/c=T/c$. This proves the assertion by induction.

## Realizing the construction in prime fields

Choose the unit $\beta$ in the hypothesis of (2). By the [binary embedding bound and the row formula](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#controlling-the-right-side), the interpolated count satisfies $`\limsup_{\theta\downarrow0}D_\beta(\theta)\le\ln M(\beta)`$. Choose a fixed $`0<c<s/100`$ so small that $`D_\beta(\theta)\le s`$ throughout $`0<\theta\le c`$. Apply (6) with $T=cn$. Use the fixed field $F=\mathbb Q(\beta)$ and write the class of $\beta$ in its unit lattice modulo torsion as $u$ times a primitive vector, $u\ne0$. Choose $`R>|u|`$ sufficiently large as below.

At $`\gg_F X/n`$ primes there is a degree-one place of $F$, giving a simultaneous reduction of its units into the prime field. Omit each $h$ sharing a factor with $p-1$. By the [Brun–Titchmarsh estimate for the original construction](the-buchstab-factor-in-counting-slow-multipliers.md#realizing-the-lower-count), the fraction of these primes losing a given $h$ is

~~~math
              \ll_F\sum_{\ell\mid h,\ \ell\ {\rm prime}}
                           \frac1{\ell-1}\ll_F 1/R .
~~~

Choose $R$ so the average omitted fraction is at most $1/4$. At $`\gg_F X/n`$ primes at least half the list remains. As before, exclude the polynomially many primes dividing the norms of $\beta^j-1$ for $`1\le j<n`$. For every retained $h$ choose the unique $`x_h`$ with $`x_h^h=\bar\beta`$. Its order is at least $n$, the graph is complete and grouping positions modulo $h$ shows $`S_n(x_h)\le nD_\beta(h/n)\le ns`$.

For any signed exponent vector as in (7) before omissions, put $`v=\mathop{\rm lcm}_{b_h\ne0} h`$, $`e=\sum_h b_hv/h`$ and $\rho=\beta^e$. For any $w$ with $w^v=\rho$, the relative norm gives

~~~math
                         v\mid ue[F(w):F]
~~~

by taking the coordinate in the unit lattice along the primitive vector. Since $v$ is coprime to $u$, the reduced denominator of $e/v$ divides $[F(w):F]$. This denominator exceeds $T/c=n$. Thus every root of

~~~math
                  \prod_{\sigma:F\hookrightarrow\mathbb C}
                                      (Z^v-\sigma\rho)
~~~

has degree greater than $n$, including after conjugation. The polynomial is monic integral and its reduction vanishes at the mixed product whenever all the participating entries were retained.

Finally $\ln v\le (c+o(1))n$ by the prime number theorem. The number of exponent vectors is $\exp(o(n))$, since (7) implies ordinary dissociation, so (5) bounds the list size by $`O(M_*(n))=o(n)`$. The log height of $\rho$ is $`O_{\beta,B}(n^2v)`$. As in the [resultant and collision argument](counting-slow-multipliers-at-logarithmic-exponent-bounds.md#excluding-collisions-after-reduction), each nonzero signed word of width at most $n$ has nonzero resultant with the displayed polynomial, of log modulus $`O_{\beta,B}(n^3v)`$. Thus at most $e^{sn/20}$ primes per word can give a zero at any of these products, including all choices of the exponent vector. The [prefix exclusion and binary collision average](the-buchstab-factor-in-counting-slow-multipliers.md#a-lower-bound-with-every-mixed-product-tested) give test $G$ outside $o(X/n)$ further primes. More than $\lceil X/n^2\rceil$ primes remain, each retaining $`\gg m_-(cn)\gg M_*(n)`$ indices. This proves (2).
