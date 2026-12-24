# A stronger distance bound for binary collisions by blocks

## How many positions have to change

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with $H=\ln M(\alpha)$ and absolute logarithmic height $h=H/d$. Suppose two different binary words have the same value when read as sums of powers of $\alpha$. Let $k$ count the positions where they differ and let $N$ be the largest such position minus the smallest. Put

~~~math
                 R=N/d,\qquad \Delta=R-1,\qquad Q=1/(Nh)=1/(RH).
~~~

We have $R\ge1$. The estimates are for sufficiently large $Q$. The constants are absolute except for the indicated dependencies.

**Theorem.** For any fixed $C>0$,

~~~math
           \boxed{\displaystyle
            \Delta\le C\,\frac{Q^{1/3}}{\ln Q}
                 \quad\Longrightarrow\quad
                     k\gg_C\frac{Q^{5/3}}{\ln Q}.}                      \tag{1}
~~~

In particular for every fixed $`R_0\ge1`$, as $H\to0$ the minimum distance in every fiber of the binary reading through width $`1+R_0d`$ is at least a constant depending on $`R_0`$ times

~~~math
                         \frac{H^{-5/3}}{\ln(1/H)} .
~~~

This also holds for words read at a reduction of $\alpha$ modulo a prime $p$ if $`p>(1+R_0d)^d\exp(R_0dH)`$. Indeed each nonzero signed difference in the indicated width has absolute norm below $p$, by bounding each conjugate using the number of positions and the larger of one and its modulus raised to the last position. Thus a collision after reduction is already a collision at $\alpha$.

The [earlier exponent](a-mean-square-cost-for-short-multiples-at-prime-powers.md) $5/4$ applies to arbitrary integer coefficients. For binary differences we can improve it by splitting the relation into short intervals. Within an interval the price of comparing two different positions is proportional to the span of the interval. The price of comparing a position to itself depends on the squared coefficient.

## Integer coefficients

More generally let a nonzero integral Laurent polynomial $F$ vanish at $\alpha$. After shifting its least exponent to zero use

~~~math
 F(T)=\sum_{j=0}^N c_j T^j,\quad c_0c_N\ne0,\qquad
 k=\#\{j:c_j\ne0\},\quad
 L=\sum_j|c_j|,\quad E=\sum_j|c_j|^2,\quad B=E/L .
~~~

Use $R,\Delta,Q$ as before. In particular $`1\le B\le\max_j|c_j|`$. For every integer $t\ge1$ we have

~~~math
 \boxed{\displaystyle
 \frac{Q}{\ln Q}\ll
      \min\left\{(L/Q)^4,\ \frac{L^2}{tQ^2}
                               +\frac{tE\ln(2Qt)}{Q}\right\}
                 +\Delta+\sqrt{\Delta k}.}                              \tag{2}
~~~

Consequently

~~~math
 \boxed{\displaystyle
    B\le\frac{\sqrt Q}{(\ln Q)^{3/2}},\qquad
    \Delta\le C\,\frac{(QB)^{1/3}}{\ln Q}
     \quad\Longrightarrow\quad
             L\gg_C \frac{Q^{5/3}}{B^{1/3}\ln Q}.}                       \tag{3}
~~~

One can use any upper bound on $B$ in its place in (3), provided both hypotheses hold with that bound. In a binary difference the coefficients are $0,1,-1$, giving $B=1$ and $k=L$. This proves (1) from (3).

## An estimate for each interval

Let $I$ be an integer interval of span $n$, with left endpoint $a$. Give its positions arbitrary real coefficients $`b_j`$. Write $`L_I=\sum_{j\in I}|b_j|`$ and $`E_I=\sum_{j\in I}|b_j|^2`$. Average over the conjugates $z$ of $\alpha$, denoting the average by $\mathbb E$. Omit zero coefficients in the definition

~~~math
        w_j(z)=\mathop{\mathrm{sgn}}(b_j)\,
                    \frac{z^{j-a}}{\max(1,|z|)^n},
        \qquad U_v(z)=\sum_{j\in I}|b_j|\,w_j(z)^v .
~~~

Then $`|w_j|\le1`$. At odd $v$ the signs in $`U_v`$ give the original coefficients. For every $`0<\rho<1`$,

~~~math
      \sum_{v\ge1}\frac{\rho^v}{v}\mathbb E|U_v|^2
          \le L_I^2\left(nh+\frac12\ln(1/\rho)\right)
                         +E_I\ln\frac1{1-\rho}.                         \tag{4}
~~~

To prove this expand the square and sum the series. For each ordered pair $(i,j)$ the contribution before multiplication by $`|b_i b_j|`$ is

~~~math
             -\mathbb E\ln|1-\rho w_i\overline{w_j}|.
~~~

Taking real parts is valid since the full sum is real. The diagonal is at most $\ln(1/(1-\rho))$ per pair. For the other pairs use

~~~math
       |1-\rho w_i\overline{w_j}|
         \ge\sqrt{\rho}\,|1-w_i\overline{w_j}|
         \ge\sqrt{\rho}\,|w_i-w_j|.
~~~

The first squared inequality has difference $`(1-\rho)(1-\rho |w_iw_j|^2)`$ and the second uses $`(1-|w_i|^2)(1-|w_j|^2)\ge0`$. The numerator of $`w_i-w_j`$ is the value of a signed binomial at $z$. Since $\alpha$ is nontorsion and $i\ne j$, this is a conjugate of a nonzero algebraic integer. Its mean log modulus is nonnegative by the norm. The denominator has mean log modulus $nh$. This proves (4).

## Assembling the blocks

Suppose the multiplicity of $\alpha$ as a root of $F$ is at least the integer $s\ge1$. We first prove

~~~math
 \boxed{\displaystyle
   \sum_{\substack{q\ {\rm odd\ prime}\\ F(\alpha^q)\ne0}}
       q^{2s-1}\exp\!\left(-\frac{(2+1/t)q}{Q}\right)
                \le \frac{3 L^2}{2tQ}+tE\ln(2Qt).}                    \tag{5}
~~~

Split the coefficient mass into $t$ consecutive blocks of equal mass $L/t$. More precisely, lay out intervals of lengths $`|c_j|`$ in order of increasing $j$ on $[0,L]$ and intersect them with the $t$ equal subintervals of $[0,L]$. For each block take as coefficient at $j$ the intersection length with the original sign. Denote these coefficients by $`b_{ij}`$ for $1\le i\le t$. A position may occur in several blocks. We have

~~~math
       \sum_i b_{ij}=c_j,\qquad \sum_i\sum_j |b_{ij}|^2\le E.
~~~

For each block use the smallest integer interval $`I_i`$ covering its nonzero coefficients. Write $`a_i`$ for its left endpoint and $`n_i`$ for its span. The right endpoint of each interval is at most the next left endpoint, so $`\sum_i n_i\le N`$. Singletons have span zero.

Apply (4) with $\rho=\exp(-1/(Qt))$ to each block. At odd $v$ the full expression $`F(z^v)/\max(1,|z|)^{Nv}`$ is a sum of the corresponding $`U_{i,v}(z)`$ with multipliers $`z^{va_i}/\max(1,|z|)^{v(N-n_i)}`$ of modulus at most one. Thus Cauchy–Schwarz gives

~~~math
 \begin{aligned}
    \sum_{v\ {\rm odd},\,v\ge1}\frac{\rho^v}{v}
        \mathbb E\frac{|F(z^v)|^2}{\max(1,|z|)^{2Nv}}
       &\le t\sum_i \sum_{v\ge1}\frac{\rho^v}{v}\mathbb E|U_{i,v}|^2
       \\ &\le t(L/t)^2\left(Nh+\frac{t}{2Qt}\right)
                                +tE\ln(2Qt).
 \end{aligned}
~~~

Here $1-e^{-1/(Qt)}\ge1/(2Qt)$. The first term on the last line is $3L^2/(2tQ)$.

Let $P$ be the monic minimal polynomial of $\alpha$. The polynomial $P^s$ divides $F$ in $\mathbb Z[T]$ by separability and monic division. At a prime $q$, $P(\alpha^q)\equiv P(\alpha)^q=0$ modulo $q$ in the ring of integers. Hence $F(\alpha^q)$ belongs to $q^s$ times this ring. When nonzero it has absolute norm at least $q^{sd}$. The geometric mean therefore gives

~~~math
                 \mathbb E\frac{|F(z^q)|^2}{\max(1,|z|)^{2Nq}}
                                   \ge q^{2s}\exp(-2q/Q).
~~~

Keeping only these odd primes proves (5). The split into real coefficients was used only for the upper bound. Divisibility uses the original integer coefficients.

## Exceptional powers and the choice of block count

For $s=1$ equation (5) bounds the number of primes $q\in[Q,2Q]$ with $F(\alpha^q)\ne0$ by a constant times

~~~math
                    \frac{L^2}{tQ^2}+\frac{tE\ln(2Qt)}{Q}.
~~~

The same bound holds with $F,\alpha$ replaced by any $f,\beta$ of coefficient length at most $L$, squared coefficient sum at most $E$, and $(\deg f)h(\beta)\le 1/Q$, provided $f(\beta)=0$. Indeed one can keep the original $\rho$ in (4) and the original $Q$ in the geometric mean lower bound. The [fourth power bound (2)](a-mean-square-cost-for-short-multiples-at-prime-powers.md#integer-coefficients-and-signed-collisions) gives the other term $(L/Q)^4$ for the same count.

Choose $f,\beta$ by taking an inclusion-minimal vanishing subsum at $\alpha$, shifting its least exponent to zero and dividing the exponents by their gcd $g$, with $\beta=\alpha^g$. All the preceding inequalities hold since $h(\beta)=gh$ and $\deg f\le N/g$. Also $\deg f/\deg\beta\le R$ because $[\mathbb Q(\alpha):\mathbb Q(\beta)]\le g$. For the $m$ primes in the interval where $f(\beta^q)=0$, the [joint power-degree bound](../../research/lehmer-mahler-measure/how-many-signs-a-relation-of-bounded-relative-width-must-use.md#normalization-and-degrees-of-powers) gives

~~~math
        \sum_q(e_q-1)\le k-2,\qquad
        e_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)] .
~~~

The minimal polynomials of $\beta$ and these $\beta^q$ are distinct by the different positive heights, and all divide $f$. This gives $`\sum_q 1/e_q\le\Delta`$. Cauchy–Schwarz yields $m^2\le\Delta(m+k-2)$, and hence $m\le\Delta+\sqrt{\Delta k}$. Counting all the primes by the prime number theorem now proves (2).

In (3) choose

~~~math
                 t=\left\lceil\frac{Q^{1/3}}{B^{2/3}\ln Q}\right\rceil,
                 \qquad L_0=\frac{Q^{5/3}}{B^{1/3}\ln Q}.
~~~

The quantity being rounded is at least one, so rounding costs at most a factor two. Substitute $E=BL$ into (2). After division by $Q/\ln Q$ the two terms in the block estimate are $`O((L/L_0)^2+L/L_0)`$ together. The width assumption gives $\Delta=o(Q/\ln Q)$ and $`\sqrt{\Delta k}\ll_C (Q/\ln Q)\sqrt{L/L_0}`$ since $k\le L$. This forces $`L\gg_C L_0`$ and proves (3).

## Higher multiplicity when many primes survive

If $F(\alpha^q)\ne0$ for at least $cQ/\ln Q$ primes in $[Q,2Q]$ with fixed $c>0$, the term involving $\Delta$ is unnecessary. For example this holds when every nontorsion root of $F$ is a conjugate of $\alpha$, or when all positive powers generate the same field and $R=o(Q/\ln Q)$. In the latter case each additional minimal polynomial occupies $d$ degrees.

With this prime count, a fixed root multiplicity of at least $s$ gives

~~~math
    B\le\frac{Q^{s-1/2}}{(\ln Q)^{3/2}}
     \quad\Longrightarrow\quad
             L\gg_{c,s} \frac{Q^{(4s+1)/3}}{B^{1/3}\ln Q}.
~~~

Indeed the left side of (5) is at least a constant times $Q^{2s}/\ln Q$. Take $t=\lceil Q^{(2s-1)/3}/(B^{2/3}\ln Q)\rceil$ and use $`\ln(2Qt)\ll_s\ln Q`$. Either term on the right of (5) carrying half the required mass gives the stated bound.

The bounds concern short relations. They leave open a uniform positive exponential rate for the number of distinct binary sums at arbitrary lengths.
