# Reversal products and folded binary sums at every prime

## Two counts from the same word

Let $p>2^{n-1}$ be prime and let $`x\in\mathbb F_p^\times`$ have order at least $n$. For a binary word $a$ of length $n$ read the **same bits** in both orders,

~~~math
      u(a)=\sum_{j=0}^{n-1}a_j x^j,\qquad
      v(a)=\sum_{j=0}^{n-1}a_j x^{n-1-j},\qquad
      \Gamma=\{(u(a),v(a)):a\in\{0,1\}^n\}.
~~~

We keep both coordinates since a forward sum alone need not specify its reverse. Let $`A_m`$ be the set of ordinary sums at this input on $m$ positions. Set $`A=A_n`$, $`S_m=\ln|A_m|`$, $`S=S_n`$, $s=S/n$, and $`Z=2S-S_{2n}`$. Consider

~~~math
       Q=\{uv:(u,v)\in\Gamma\},\qquad
       T_h^\pm=\{u\pm x^h v:(u,v)\in\Gamma\}
                           \qquad(0\le h\le n).
~~~

Up to a fixed nonzero scale, $Q$ records the sum of $x^{i-j}$ over ordered pairs of selected positions. $`T_n^+`$ consists of binary palindromes of length $2n$.

Use $n$ sufficiently large and $s$ sufficiently small. Put $e=Z/\ln(1/s)$. If the input minimizes $`|A|`$ over $n^3$-bit primes and multipliers of order at least $n^3$, one can use $e=s^\eta Z$ throughout for an absolute $\eta>0$.

**Theorem.** For all these inputs,

~~~math
 \boxed{\begin{aligned}
       S-O(e+\ln(2+S))&\le\ln|Q|\le S+O(e),
          \\ \ln|T_h^\pm|&=\tfrac12 S_{n+h}+O(e)
                                     \qquad(0\le h\le n).
 \end{aligned}}                                                       \tag{1}
~~~

The bounds for $Q$ hold uniformly also for the range of $uv+c u+d v$ with **any** $`c,d\in\mathbb F_p`$. More precisely the number of ordered pairs of points of $\Gamma$ having equal values of this polynomial is at most

~~~math
                  (1+S)\exp(S+O(e)).                                  \tag{2}
~~~

We count distinct points of $\Gamma$, irrespective of the number of words representing each.

In particular the log ratio between a product count and a palindrome count is

~~~math
               \ln\frac{|Q|}{|T_n^+|}
                    =\frac{Z}{2}+O(e+\ln(2+S)).                        \tag{3}
~~~

We derive the [consequence for the growth problem](#the-series-of-single-word-counts) below. The proof of (2) uses the involution on a quadratic extension to improve the exponent in a direction count. It does not require equality of the modular and algebraic partitions.

## Two coordinates and one direction

Write

~~~math
 B(\lambda)=|A+\lambda A|,\qquad
 P_\lambda(u,v)=u+\lambda v,\qquad
 m(\lambda)=\max_t\#\{b\in\Gamma-\Gamma:P_\lambda(b)=t\}.
~~~

We will prove for all $T>C e$ with an absolute $C$,

~~~math
 \boxed{\displaystyle
          \#\{\lambda\in\mathbb F_p:m(\lambda)\ge\exp(T)\}
                \le\exp(S-2T+O(e)).}                                  \tag{4}
~~~

The same maximum for the vertical projection onto the second coordinate is at most $\exp(O(e))$.

We spell out the input from the [simultaneous height estimates (1)–(5)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#one-field-for-every-small-dilate). There is one nontorsion unit $\alpha$ reducing to $x$, with reciprocal minimal polynomial, field $K=\mathbb Q(\alpha)$ of degree $k\ll e$ and field height $`H_K(\alpha)\le s`$. The height uses local degree weights, without dividing by the field degree. We have $1\ll e$. Write $\mathcal A$ for the ordinary length-$`n`$ binary sums at $\alpha$. Then for each fixed integer $j\ge1$,

~~~math
                    \ln|j\mathcal A|\le S+O_j(e).
                                                                         \tag{5}
~~~

Here $j\mathcal A$ is the sum of $j$ copies. Indeed the [single-count proof after (8)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#a-single-factor-chosen-before-testing-the-dilates) bounds the log volume of the remainder zonotope at a monic divisor of degree $O(e)$ containing this factor by $S+O(e)$. Applying the same unit-cell bound to $j$ copies multiplies the volume estimate by at most $(j+1)^{O(e)}$. Reciprocity is the [marked factor property](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). For winners the sharper common error follows from the [rank estimate used for (5)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#at-one-length).

For each $\lambda\ne0$ with $`\ln B(\lambda)<2S-C_0 e`$, there is $\beta\in K^\times$ reducing to $\lambda$ such that

~~~math
 \begin{aligned}
         H_K(\beta)&\le\ln B(\lambda)-S+O(e),
         \\ \ln|\mathcal A+\beta\mathcal A|&\le\ln B(\lambda)+O(e).
 \end{aligned}                                                        \tag{6}
~~~

The fixed constant $`C_0`$ can be enlarged at will.

Let $`a\mapsto a^*`$ be the field automorphism sending $\alpha$ to $\alpha^{-1}$. Define $`J(a)=\alpha^{n-1}a^*`$, so $J^2=1$ and $J\mathcal A=\mathcal A$. The set $\Gamma$ is the reduction of $`\{(a,J(a)):a\in\mathcal A\}`$. It is centrally symmetric and $`S\le\ln|\Gamma|\le S+O(e)`$. Each fixed sum or difference of copies of $\Gamma$ has log size at most $S+O(e)$ by (5).

We use the following elementary bound several times. For a homomorphism $\pi$ and finite sets $D,V$, each fiber of $\pi$ on $D$ has size at most $`|D+V|/|\pi V|`$. Add to that fiber one representative per output on $V$. The sum determines the representative and then the fiber point. In particular projection onto either coordinate on $\Gamma-\Gamma$ has maximum fiber $\exp(O(e))$.

### A squared fiber bound

Set $X(u,v)=(xu,x^{-1}v)$. The sum $\Gamma+X\Gamma$ and every fixed sum of its copies and their negatives have log size at most $S+O(e)$. Indeed over the unit use $J(\alpha a)=\alpha^{-1}J(a)$ and $`\alpha\mathcal A\subseteq\mathcal A+\{0,\alpha^n\}`$. In particular the first coordinate on $(\Gamma-\Gamma)+X(\Gamma-\Gamma)$ has fibers of size $\exp(O(e))$, using $V=\Gamma$ above.

Take a largest fiber $D$ for $m(\lambda)$ with $\lambda\ne0$. For $`b_i=(u_i,v_i)\in D`$ send a pair to

~~~math
                    (u_1+xu_2,\ v_1+xv_2).
~~~

The image lies on one fiber of $`P_\lambda`$. The number of outputs is at most $\exp(2S+O(e))/B(\lambda)$ by the elementary bound with $V=A^2$. Indeed both output coordinates belong to $A-A+x(A-A)$.

For a fixed output, $`v_1+x^{-1}v_2`$ has at most $\exp(O(e))$ choices by the preceding first-coordinate bound applied to $`b_1+Xb_2`$. Since $x\ne x^{-1}$ the two second-coordinate values recover $`v_1,v_2`$. The original fiber equation then recovers both first coordinates. This proves

~~~math
                 m(\lambda)^2 B(\lambda)
                         \le \exp(2S+O(e)).                            \tag{7}
~~~

### Rich directions have relative norm one

For $m(\lambda)\ge\exp(T)$ and $T>C e$, the coordinate bounds exclude zero and (7) supplies (6). The reduction map on

~~~math
            (\mathcal A-\mathcal A)+\beta(\mathcal A-\mathcal A)
~~~

has maximum fiber at most $\exp(O(e))$. Use the elementary bound with $V=\mathcal A+\beta\mathcal A$. Its reduction has $B(\lambda)$ elements, and the enlarged set has size at most $B(\lambda)\exp(O(e))$ by (5)–(6). To justify the enlargement, for a summand $U$ of $U+V'$ take maximal disjoint translates of $U$ with centers in $V'$. There are at most $`|U+V'|/|U|`$ such translates and $V'$ is covered by their centers plus $U-U$. Thus replacing $U$ by any fixed sum and difference of itself costs $\exp(O(e))$ when $U=\mathcal A$ or $\beta\mathcal A$. Apply this in turn to both summands.

If $`\beta\beta^*\ne1`$, the additive map

~~~math
                      a\longmapsto a+\beta J(a)
~~~

is injective. A vector in its kernel satisfies $`a=\beta\beta^*a`$. Each distinct point in the chosen fiber on $\Gamma-\Gamma$ comes from a distinct $a\in\mathcal A-\mathcal A$. Their images in $K$ would therefore give at least $\exp(T)$ distinct elements in one reduction fiber, a contradiction. Thus $`\beta\beta^*=1`$.

Write $F$ for the fixed field, so $[K:F]=2$. For such a $\beta$ take $b\in K^\times$ with $`\beta=b/b^*`$. Use $b=1+\beta$ unless $\beta=-1$, in which case use $\alpha-\alpha^{-1}$. The map

~~~math
      \beta\longmapsto
       [\,b+b^*:\alpha b+\alpha^{-1}b^*\,]\in\mathbb P^1(F)
~~~

is injective, since the matrix on the pair $`(b,b^*)`$ has nonzero determinant. The height of this point over $K$ is at most $`H_K(\beta)+O(k)`$ by the triangle inequality at every place and $`H_K(\alpha^{\pm1})\le s`$. Its height over $F$ is half as large. Apart from the point at infinity, the [one-coordinate packing bound (14)](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#packing-one-more-coordinate) bounds the number of points of height at most $L$ over $F$ by $\exp(2L+O(k))$. By (6)–(7), $`H_K(\beta)\le S-2T+O(e)`$. Distinct residues require distinct lifts, proving (4).

## Products of a word and its reversal

For each difference $(a,b)\in\Gamma-\Gamma$, equality at $(u,v)$ and $(u+a,v+b)$ for the polynomial $uv+c u+d v$ requires

~~~math
                    b u+a v=-ab-ca-db .
~~~

If $a b\ne0$, the number of possible base points is at most $m(a/b)$, since $0\in\Gamma$. For each fixed $\lambda=a/b$ the number of such differences is at most $m(-\lambda)$. The zero difference contributes $`|\Gamma|`$. The nonzero differences on the axes cost $\exp(O(e))$ in total by the coordinate bounds.

There are at most $`|\Gamma-\Gamma|\le\exp(S+O(e))`$ represented ratios. For either sign, over this list the sum of $m(\pm\lambda)^2$ is at most $(1+S)\exp(S+O(e))$. Indeed the values below $\exp(C e+1)$ satisfy this directly. For the rest group $\ln m$ into unit intervals and use (4) on each, with at most $O(1+S)$ intervals. Cauchy–Schwarz on $m(\lambda)m(-\lambda)$ now gives (2). Another Cauchy–Schwarz bounds the support size below by $`|\Gamma|^2`$ divided by this collision count. The upper bound is $`|\Gamma|`$, proving the first line of (1).

In fact the same argument gives (2) for every nondegenerate quadratic form in the two coordinates, with arbitrary linear part. The polar form gives an invertible linear transformation of the difference vector, hence a permutation of the projective directions. Include the vertical direction with the coordinate fiber bound. Group the differences by direction and apply Cauchy–Schwarz exactly as before. Here nondegeneracy means the polar form has rank two.

## Folding a word at any of the cuts

For $\lambda\ne0$, the largest fiber on $\Gamma$ is at most $m(\lambda)$. By (7),

~~~math
               \ln|P_\lambda(\Gamma)|
                         \ge\tfrac12\ln B(\lambda)-O(e).               \tag{8}
~~~

The reverse inequality up to $O(e)$ is automatic when $`\ln B(\lambda)\ge2S-C_0 e`$. In the other case suppose the lift $\beta$ in (6) satisfies $`\beta\beta^*=1`$. Then $`J_\beta(a)=\beta J(a)`$ is an involution over $F$. The two images

~~~math
                  U_\pm=(1\pm J_\beta)\mathcal A
~~~

lie in complementary subspaces. Their sum has size $`|U_+||U_-|`$ and lies in $2\mathcal A+\beta(\mathcal A-\mathcal A)$, which has size at most $B(\lambda)\exp(O(e))$ by (5)–(6) and the enlargement argument.

To compare the two sizes take $\gamma=\alpha-\alpha^{-1}$. We have $`\gamma^*=-\gamma`$, so $`\gamma U_\pm=(1\mp J_\beta)(\gamma\mathcal A)`$. The set $\gamma\mathcal A$ is contained in a bounded number of translates of $\mathcal A-\mathcal A$, by shifting the word by one position in each direction. Moreover

~~~math
             |U_\pm-U_\pm|\le |U_\pm|\exp(O(e)).
~~~

Indeed for the map $`1\pm J_\beta`$ take one representative per output on $\mathcal A-\mathcal A$ and add every point of a largest fiber on $\mathcal A$. The sums lie in $2\mathcal A-\mathcal A$ and are distinct. Use (5) and the lower bound $`|\mathcal A|/|U_\pm|`$ for that fiber. This proves $`|\ln|U_+|-\ln|U_-||=O(e)`$, and reducing $`U_+`$ bounds $`\ln|P_\lambda(\Gamma)|`$ above by $\tfrac12\ln B(\lambda)+O(e)$.

Apply this with $\lambda=\pm x^h$, $0\le h\le n$. In the case using (6) the lift must equal $\pm\alpha^h$. Otherwise the nonzero difference has height at most $2S+O(e)$ by (6), $`hH_K(\alpha)\le S`$ and the height triangle bound. Its reduction is zero at the chosen prime over $p$, forcing height at least $\ln p$ by the product formula. This is impossible for small $s$. Thus $`\beta\beta^*=1`$ in this case, as required.

Finally $`B(\pm x^h)=|A+x^h A|`$ by central symmetry. The sum contains $`A_{n+h}`$, and

~~~math
                    \ln B(\pm x^h)\le S_{n+h}+O(e).
~~~

Indeed $`A_{n+h}`$ has both $A$ and $x^h A$ separately as summands. Adjoin each one using the enlargement argument and (5) after reduction. This proves the second line of (1).

## The series of single-word counts

At a minimizing input for the $n^3$-bit experiment define

~~~math
                   D(n,h)=2\ln\frac{|Q|}{|T_h^+|}.
~~~

Both logarithms are counts with just **one word** of $n$ bits. In fact $Q$ is the range of a quadratic function on these bits, and $`T_h^+`$ is the range of one finite difference of that function, up to translation and scaling. Extend $Q(a)=u(a)v(a)$ to all coefficient vectors over the prime field. Choose a vector $b$ with $u(b)=x^h$ and $v(b)=1$. The two columns at positions zero and one have determinant $x^{n-2}(1-x^2)\ne0$, so these two positions suffice for every $h$. Then

~~~math
         Q(a+b)-Q(a)-Q(b)=v(b)\big(u(a)+x^h v(a)\big).
~~~

Here are the bounds needed in the series. Write $`s_i=r(2^i)`$. For each $n=2^i$ choose any minimizing input. Then

~~~math
 \frac{D(n,n)_+}{S}=\frac{Z}{S}
                +O\left(s^\eta\frac{Z}{S}+\frac{\ln(2+S)}{S}\right).
                                                                         \tag{9}
~~~

The two error terms have finite sum on every sufficiently small-rate tail. For the first, $`Z/S\le 2(s_i-s_{i+1})/s_i`$ and the integral of $t^{\eta-1}$ converges at zero, taking $`\eta<1`$. For the second use the [dyadic degree bound](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) $`s_i\gg i^{-3}`$. Thus (9) and the [dyadic comparison (9)](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#recovering-the-rate-drops) give a necessary and sufficient boundedness test for uniform growth. It suffices to bound

~~~math
              \sum_{i\ge I}\frac{D(2^i,2^i)_+}{2^i s_i}\,t^{i-I}       \tag{10}
~~~

along any real sequence $t\uparrow1$, using one winner per length. If no small-rate tail occurs, growth already holds.

For coefficient one in the Abel comparison, take the [subdivision used for (10)](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#recovering-the-rate-drops), $N=2^i$, $`L_i`$ the least power of two at least $`s_i^{-\beta}`$ capped at $N$, $`h=N/L_i`$, $n=N+jh$. For sufficiently small fixed $\beta>0$ use

~~~math
           W_i=\sum_{j=0}^{L_i-1}
                    \left(\frac{D(n,h)-S(1-h/n)}{S(1+h/n)}\right)_+ .
~~~

For some $\delta>0$, at all sufficiently late $I$ of sufficiently small rate,

~~~math
      \sum_{i\ge I}|W_i-\ln(s_i/s_{i+1})|\ll s_I^\delta .             \tag{11}
~~~

Indeed (1) gives $`D(n,h)=2S-S_{n+h}+O(s^\eta Z+\ln(2+S))`$. The first error divided by $S$ sums exactly as in the cited subdivision proof, taking its auxiliary exponent at most $\eta$ and larger than $\beta$. For the second $`s\asymp s_i\gg i^{-3}`$ and $`L_i\ll i^{3\beta}`$, giving an exponentially small tail. This proves (11).

Thus the Abel series of the $`W_i`$ differs from the Abel means of $`\ln(s_I/s_{i+1})`$ by a series absolutely convergent at one. Positivity makes the Tauberian implication immediate once boundedness is known. In particular, under failure the ratio of the quadratic range to its finite difference range must have nonsummable positive log excess in (10). The bounds here do not prove its summability.

## All scales inside one prime cycle

There is a finite comparison with no choice of winners, no change of prime, and no hypothesis about the rate at the end of the interval. Let $p$ be an odd prime of $N\ge3$ bits, $`\mathop{\mathrm{ord}}_p(x)\ge N`$, $`J=\lfloor\log_2 N\rfloor`$. For $m=2^i$ and $`0\le i<J`$ use only the two log counts

~~~math
 \begin{aligned}
    q_i&=\ln\#\left\{\sum_{j,k\in E}x^{j-k}:E\subseteq\{0,\ldots,m-1\}\right\},
    \\ t_i&=\ln\#\left\{\sum_{j\in E}(x^{-j}+x^{j+1}):
                                      E\subseteq\{0,\ldots,m-1\}\right\}.
 \end{aligned}
~~~

These are $`\ln|Q|`$ and $`\ln|T_m^+|`$ at length $m$ after rescaling and reversing the order of the bits. The sums defining them are nested in $i$. Fix a sufficiently small absolute $\tau>0$ and put

~~~math
   W(p,x)=\sum_{\substack{0\le i\lt J\\q_i\le \tau\,2^i}}
              \left(\ln\frac{q_i}{t_i}\right)_+,\qquad
   L(p,x)=\ln\frac{N}{\ln|A_N|}.
~~~

Both counts are positive for $N\ge3$ by the empty set and a singleton. Then

~~~math
       \boxed{\displaystyle
         W(p,x)=L(p,x)+O_\tau\big(\ln(2+L(p,x))\big).}                \tag{12}
~~~

In particular **uniform exponential growth is equivalent to an absolute upper bound on this finite sum** over all original primes and multipliers. If growth fails, the ratio $W/L$ tends to one along every sequence on which $`\ln|A_N|/N\to0`$.

To prove this, let $`\sigma_i=S_{2^i}/2^i`$ and $`\ell_i=\ln(1/\sigma_i)`$ for $0\le i\le J$. Concatenation and monotonicity of support give $`\sigma_i/2\le\sigma_{i+1}\le\sigma_i`$. Thus

~~~math
  \Delta_i=\ell_{i+1}-\ell_i\in[0,\ln2],\qquad
  Z_i=2 S_{2^i}-S_{2^{i+1}}=2 S_{2^i}(1-e^{-\Delta_i}).
~~~

Also $`\ell_J=L+O(1)`$ by comparing $N$ with the last dyadic width.

For $m\ge2$ we have

~~~math
                         S_m\le 3q_i+\ln4,\qquad q_i\le 2S_m.           \tag{13}
~~~

Indeed fix the first two bits to zero. The three products from such a word and from flipping either one of those bits determine two independent linear forms of $(u,v)$ by subtraction. Their coefficient determinant is nonzero by $x^2\ne1$. Thus the remaining positions admit at most $`\exp(3q_i)`$ distinct forward values. The upper bound uses $`\Gamma\subseteq A_m^2`$.

Consequently every included index has $`\sigma_i\le5\tau`$ since $`q_i\ge\ln2`$, and every omitted index has $`\sigma_i>\tau/2`$. We can take $\tau$ small enough that only large $m$ occur in the sum. The contributions of all omitted $`\Delta_i`$ together are $`O_\tau(1)`$ by monotonicity of $`\ell_i`$ and the single-step bound.

At an included index, applying (1) with the general error gives

~~~math
 \begin{aligned}
       q_i&=S_m+O(Z_i/\ell_i+\ln(2+S_m)),
       \\ t_i&=S_m e^{-\Delta_i}+O(Z_i/\ell_i).
 \end{aligned}
~~~

The quantities being compared with $`S_m`$ are bounded below by a fixed positive multiple of $`S_m`$, by (13) and smallness of $\tau$. Taking the log ratio and using that the positive part is a contraction gives

~~~math
       \left|\left(\ln(q_i/t_i)\right)_+-\Delta_i\right|
           \ll \Delta_i/\ell_i + \ln(2+S_m)/S_m .                       \tag{14}
~~~

The first errors sum to $`O(\ln(2+\ell_J))`$ by comparison with the integral of $1/u$ over the consecutive intervals $`[\ell_i,\ell_{i+1}]`$ of bounded length. For the second, (5) and the [lower bound (3) over units](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) give $`S_m\gg 2^i/(1+i)^3`$ at every included index, since the lifted log count is at most $`S_m+O(Z_i/\ell_i)\ll S_m`$. Thus the second errors sum to $O(1)$. Telescoping proves (12).

The left side of (12) is computed entirely from subsets in one prime cycle. For example, proving that the product count never exceeds the palindrome count at the included indices, apart from a uniformly bounded number of exceptions, would suffice since the individual summands there are bounded. The estimate (12) does not establish this restriction.
