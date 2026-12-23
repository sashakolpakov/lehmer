# From a ratio of differences to an entire digit alphabet at the square

## A finite implication

Let $p$ have $n$ bits and let $x$ have order at least $n$ modulo $p$. Use

~~~math
 \begin{aligned}
   A&=\sum_{i=0}^{n-1}\{0,x^i\},&
   S&=\ln|A|,&
   k&=\log_2(|A+A|/|A|),
   \\ B_m&=\sum_{i=0}^{m-1}\{0,x^{2i}\},&
   D_m&=B_m-B_m,&
   U_m&=\{u/v:u,v\in D_m,\ v\ne0\}.
 \end{aligned}
~~~

Restrict to

~~~math
            S\le10^{-7}n,\qquad \sqrt n/2\le k\le2\sqrt n .            \tag{1}
~~~

**Remaining inequality.** Is there an absolute $C$ such that at arbitrarily large $n$, every input in (1) satisfies

~~~math
 \boxed{\displaystyle
      x\in U_n\quad\Longrightarrow\quad
      n\in U_{\lceil C\sqrt n\ln n\rceil}\ ?}                         \tag{2}
~~~

Here $n$ on the right is the ordinary integer reduced modulo $p$. The conclusion asks for a single collision between distinct pairs under $(a,b)\mapsto a+nb$ on $`B_m^2`$.

This is equivalent to uniform exponential growth of $`|A|`$ over **all** eligible primes and multipliers. In fact (2) is still equivalent when the conclusion requires the following much larger set inside $`B_m`$, for some $b,w$ with $w\ne0$,

~~~math
           b+w\sum_{i=0}^{m-1}[-n,n]_{\mathbb Z} x^i
                            \ \subseteq\ B_m.                         \tag{3}
~~~

The input and output have the **same number of digits**. The input uses consecutive powers and the output uses even powers. We prove both versions unconditionally at

~~~math
               m=\left\lceil C\sqrt n\,
                        \frac{(\ln n)^4}{(\ln\ln n)^3}\right\rceil       \tag{4}
~~~

for sufficiently large absolute $C$ and every sufficiently large $n$. For the single ratio one can even drop the premise $`x\in U_n`$ and require $`U_m`$ to contain every integer from one to $n$. This holds at (4) and is equivalent to uniform growth at the shorter length in (2). Removing the factor $(\ln n/\ln\ln n)^3$ is open.

## What the first ratio detects

At all sufficiently large $n$ under (1) use [the degree estimate (3)](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row) on the full set $A$. This supplies a nontorsion algebraic unit $\theta$ reducing to $x$, with degree $d$ and log measure $H$ satisfying

~~~math
     nH\le S\le nH+d\ln(8n),\qquad
     d\le(1+o(1))k,\qquad 0\lt H\le 10^{-7}.                             \tag{5}
~~~

We have the exact alternative

~~~math
       \boxed{\displaystyle
        x\in U_n\quad\Longleftrightarrow\quad
                       \mathbb Q(\theta)=\mathbb Q(\theta^2).}         \tag{6}
~~~

For necessity, write a ratio equality as $f(x^2)=xg(x^2)$ with $f,g$ of degree below $n$, coefficients in $`\{0,1,-1\}`$, and $g(x^2)\ne0$. It lifts to an equality at $\theta$. Throughout, a nonzero value at $\theta$ of a polynomial $F$ of degree at most $3n$ and coefficient one-norm at most $10n^2$ has absolute norm at most $`\exp(3nH+d\ln(10n^2))<p`$. Thus it cannot vanish on reduction. The lifted ratio expresses $\theta$ in $\mathbb Q(\theta^2)$.

For each $1\le m\le n$ let $`R_m`$ be the largest nonnegative integer $R$ such that

~~~math
     b+w\sum_{i=0}^{m-1}[-R,R]_{\mathbb Z} x^i
                           \ \subseteq\ B_m
                      \quad\text{for some } b\in\mathbb F_p,\ w\in\mathbb F_p^\times .               \tag{7}
~~~

Here only $w$ must be nonzero. We have $`|B_m|\le 2^m`$ and $`B_m`$ is proper even at $m=n$ by the norm packing bound $`|B_m|\le e^{2nH}(1+2n)^d<p`$. Thus $`R_m`$ is finite. Put $`h_m=\ln\max(1,2R_m)`$.

If the fields in (6) agree, we have, uniformly over $1\le m\le n$,

~~~math
       \boxed{\displaystyle
          (m-1)H/d-C_0\ln(2n)\le h_m\le (m-1)H/d}                     \tag{8}
~~~

with an absolute constant $`C_0`$. If the fields differ then every $`h_m`$ vanishes. In fact for $m\ge2$, a positive $`R_m`$ supplies the differences $w,wx$ and implies $`x\in U_n`$. For $m=1$ the output has only two elements.

For the lower bound apply [the simultaneous embedding theorem (2)–(3)](exact-affine-embeddings-into-every-stride-with-fixed-extra-length.md#independent-targets-at-several-powers) with $Q=q=2$, $a=0$, $T=1$ and $v=L=m$. Its only degree requirement is exactly the field condition in (6). The available output positions are $0,2,\ldots,2m-2$. It suffices that

~~~math
                     mH\ge d\ln R+C_1 d\ln(2dm).
~~~

The integral scale stays nonzero on reduction. It is the difference of two output readings, from the zero input and the unit input at the constant position, so the norm bound applies. Taking the integer part of $`\exp(mH/d-C_1\ln(2dm))`$ when this is at least one proves the lower bound. At $m=n$ it gives $`R_n\ge1`$, since $H^{-1}\ll\ln^3(2d)$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and (5). This proves the reverse implication of (6).

### Lifting an arbitrarily large alphabet one digit at a time

Suppose $`R_m\ge1`$. Choose an output word for every input in (7), and lift each output word by evaluating at $\theta^2$. Let $w'$ be the lifted difference from zero input to unit input at the constant digit. It is a nonzero algebraic integer. Along any edge of the input cube increasing a single digit at position $i$ by one, the lifted output difference equals $w'\theta^i$. Indeed this identity holds modulo $p$ and the comparison involves just four binary words with shifts, of degree below $3n$. Its norm bound is independent of $`R_m`$. The cube is connected, so the entire affine inclusion lifts with scale $w'$.

In each embedding, average convex hull widths over projection angles as in the [width bound (5)](exact-affine-embeddings-into-every-stride-with-fixed-extra-length.md#independent-targets-at-several-powers). Writing $`\rho=|\sigma\theta|`$ gives

~~~math
      2R_m|\sigma w'|
           \le \frac{\sum_{i=0}^{m-1}\rho^{2i}}{\sum_{i=0}^{m-1}\rho^i}
           =\frac{1+\rho^m}{1+\rho}
           \le\max(1,\rho^{m-1}).
~~~

Multiplying and using $`|N(w')|\ge1`$ proves the upper bound of (8).

### An interval of integer ratios without a field condition

For every input in (1), with **no premise on $`x\in U_n`$**, define

~~~math
  l_m=\max\{l\le p-1:\{1,\ldots,l\}\subseteq U_m\},\qquad
  g_m=\tfrac12\ln\max(1,l_m/m),\qquad 1\le m\le n .
~~~

Then (8) also holds with $`g_m`$ in place of $`h_m`$, enlarging the absolute $`C_0`$ if necessary. In fact

~~~math
       \frac{2(m-1)H}{d}-O(\ln(2n))
               \ \le\ \ln l_m
               \ \le\ \frac{2(m-1)H}{d}+\ln m .                     \tag{9}
~~~

For the lower bound take the unit $\gamma=\theta^2$, with degree $d'$ and log measure $H'$. We have $H'\le2H$ and $H'/d'=2H/d$ even if the degree drops. Apply the [embedding theorem](exact-affine-embeddings-into-every-stride-with-fixed-extra-length.md#independent-targets-at-several-powers) to $\gamma$ with $Q=T=1$, $v=1$ and $L=m-1$ for $m\ge2$. There is no restriction on conjugate quotients in this case. We obtain $`b+w[-R,R]_{\mathbb Z}\subseteq B_m`$ whenever

~~~math
          (m-1)H'\ge d'\ln R+C_4 d'\ln(2d'm).
~~~

Again $w$ survives reduction by the binary difference bound. All integers through $R$ are ratios using the same denominator $w$. This proves the lower bound, using $`l_m\ge1`$ when the estimate is trivial.

For the upper bound test just the integer $a=\lfloor m\exp(2(m-1)H/d)\rfloor+1$. It is below $p$. Membership in $`U_m`$ would give $f(\theta^2)=a g(\theta^2)$ for ternary polynomials of degree below $m$ and $g(\theta^2)\ne0$. Indeed the norm bound for lifting this larger comparison has logarithm at most $`2(m-1)H+d\ln(m(1+a))\le4nH+O(d\ln(2n))<\ln p`$. But the left side of the equality has absolute norm at most $m^d e^{2(m-1)H}$ and the right side has norm at least $a^d$, a contradiction. This proves (9).

## The shorter length and its converse

The upper estimate on the required length follows by setting $R=n$ in the construction. It suffices that $`m\ge C_2d\ln(2n)/H`$. This gives (4) by (5) and the degree bound. If uniform growth holds then $H$ stays bounded below by (5), giving (3) at the shorter length in (2). Taking the constant inputs $0,1,n$ gives the pair of differences required by (2). The same sufficient length gives $`l_m\ge n`$ without the premise, by (9).

Conversely assume uniform growth fails. We can choose inputs at **every sufficiently large** bit length with

~~~math
             H\to0,\qquad d\sim k\sim\sqrt n,\qquad
                       \mathbb Q(\theta)=\mathbb Q(\theta^2).         \tag{10}
~~~

Here is the detail concerning squaring. In the [construction at every bit length](a-single-missing-value-for-any-primitive-list-of-weights.md#why-one-deficit-suffices), take the starting units $\beta$ with no torsion quotients by [grouping conjugates](exact-affine-embeddings-into-every-stride-with-fixed-extra-length.md#returning-to-the-finite-question). The [root construction](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#realizing-large-delays-at-every-size) uses $t\equiv1\bmod B!$ with $B$ arbitrarily large. Thus $t$ may be taken odd. For $\theta^t=\beta$, two opposite conjugates of $\theta$ would give opposite conjugates of $\beta$, impossible. The cited construction realizes these units with order at least $n$, taking $d\sim\sqrt n$ and then using binary doubling as $H\to0$. We use these actual units for (5)–(8), which require only the stated bounds and reduction. Thus (1) and the premise of (2) hold eventually.

If $`n\in U_m`$ for $m\le n$, then two nonzero ternary readings give $f(\theta^2)=ng(\theta^2)$ by the same norm comparison. The absolute norm of the left side is at most $m^d e^{2(m-1)H}$ and that of the right side is at least $n^d$. Therefore

~~~math
                2(m-1)H\ge d\ln(n/m).                                \tag{11}
~~~

At $m=\lceil C\sqrt n\ln n\rceil$ this forces $H\ge 1/(4C)-o(1)$ on (10). This proves the converse even for the single pair. In particular on (10) the first length for that pair and the first length for (3) are both of order $d\ln n/H$. For the first length, (4) guarantees $\ln(n/m)\ge(1/2-o(1))\ln n$ there.

## The finite Abel average

For all inputs in (1) use the coefficients $`g_m`$ of the integer ratio estimate. On the subfamily $`x\in U_n`$ we can alternatively use the affine alphabet coefficients $`h_m`$. Write $`c_m`$ for either choice and form the polynomials

~~~math
             F(z)=\sum_{m=1}^n c_m z^{m-1},\qquad
             P(z)=\sum_{m=1}^n(m-1)z^{m-1}.
~~~

At every $1/2\le z\le1$ we have

~~~math
     0\le H-d F(z)/P(z)
           \le C_3 d\ln(2n)\big(1-z+1/n\big).                       \tag{12}
~~~

Sum (8) with these weights. With $u=\min(n,1/(1-z))$, interpreted as $n$ at one, the sum of the weights is at most $u$ and the terms with $u/2\le m-1\le u-1$ give $P(z)\gg u^2$ for $u\ge4$. For smaller $u$ use the term $m=2$.

### One fixed averaging scale

There is no need to fit a constant in the choice of $z$. Put $b=\ln(2n)$, $W=kb$, and define

~~~math
      z=e^{-1/W},\qquad G_b(z)=\sum_{m=1}^n (c_m-b)_+ z^{m-1},
      \qquad J_b=\frac{kG_b(z)}{P(z)},\qquad \tau=\frac{kH}d .
~~~

A term is positive precisely when $`l_m>4mn^2`$ for the ratio statistic, or $`R_m>n`$ for the alphabet statistic. Uniformly on the respective families we have

~~~math
 \boxed{\displaystyle
 (1-o(1))\tau\, e^{-(1+C_0)/\tau}
           \le J_b\le (1+o(1))\tau\,e^{-1/\tau}.}                     \tag{13}
~~~

More generally the same proof works for $\ln(2n)\le b\le(\ln n)^5$ with $W=kb$ and the lower exponent replaced by $`-(1+C_0\ln(2n)/b)/\tau`$.

Indeed by (8), after multiplication by $k$, the summands before weighting are between $`\tau(j-u)_+`$ at

~~~math
         u_+=\frac{W}{\tau}\left(1+\frac{C_0\ln(2n)}b\right)
         \quad\text{and}\quad u_-=\frac{W}{\tau},\qquad j=m-1,
~~~

where the larger shift gives the lower bound. For integer $a\ge0$ the exact identity is

~~~math
        \sum_{j\ge0}(j-a)_+ z^j = z^a\sum_{j\ge0} jz^j .
~~~

Rounding a real shift either way therefore costs at most a factor $e^{1/W}$. Both shifts are $O(\sqrt n(\ln n)^8)=o(n)$ by (5) and $H^{-1}\ll\ln^3(2d)$. Truncating to $j\lt n$ costs a relative $o(1)$ even for the shifted sums. Indeed the relative tail is at most $`O((1+n/W)e^{-(n-u_+-1)/W})`$. This proves (13). In particular for $b=(\ln n)^5$ we obtain the relative asymptotic

~~~math
                   J_b=(1+o(1))\tau\, e^{-1/\tau},                    \tag{14}
~~~

since $\tau^{-1}\ll\ln^3(2n)$. The estimate remains relative even when $\tau$ tends to zero.

Consequently at the original choice $b=\ln(2n)$, uniform growth is equivalent to $`J_b\ge\eta`$ for some absolute $\eta>0$ at arbitrarily large $n$ and all inputs of the respective family. Under growth, (5) bounds $\tau$ below. Under failure, (10) gives $\tau\to0$. The same equivalence holds with $k F(z)/P(z)$, using $`G_b\le F`$ for the lower bound and (12) for the upper bound. The missing positive estimate is for these finite averages. The transformation and its error are explicit.
