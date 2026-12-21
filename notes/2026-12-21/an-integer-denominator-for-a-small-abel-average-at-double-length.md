# An integer denominator for a small Abel average at double length

## The finite inequality

Let $p$ be an $m$-bit prime, $`y,z\in\mathbb F_p^\times`$ of orders at least $m$ and greater than $m$ respectively. Write

~~~math
 B_l=\sum_{i=0}^{l-1}\{0,y^i\},\quad B=B_m,\quad
 S=\ln|B|,\qquad f(a)=\ln\frac{|B+aB|}{|B|}.
~~~

Measure the increase from doubling the length in the **same prime cycle**. Assume

~~~math
      \Lambda=\ln\frac{|B_{2m}|}{|B_m|}=f(y^m),\qquad
      s=S/m\le\rho ,
~~~

where $\rho>0$ is a sufficiently small absolute constant. Set $L=\ln(1/s)$, $\eta=(\ln L)/L$, $r=1-1/m$, and

~~~math
        F(z)=\frac{\sum_{j=1}^m r^{j-1} f(z^j)}
                      {\sum_{j=1}^m j r^{j-1}},\qquad
        U=\{a\in\mathbb F_p^\times:f(a)\le S/2\}.
~~~

Let $I=I(U,y)$ be the [least positive integer label](a-single-integer-from-the-products-of-ordinary-signed-sums.md#the-integer-and-the-theorem) at $y$. The labels are integers on $U$, vanish at $1$ and satisfy $g(a)+g(b)=g(c)+g(d)$ whenever $ab=cd$ in this table.

**Theorem.** At every sufficiently large prime, if $mF(z)\le\Lambda/100$, then all $z^j$ for $1\le j\le m$ belong to $U$. There are coprime integers $c,t$ with $`1\le |c|\le t/99`$ and an integer $w\ge1$ with the following properties. Put $`d_0=m\bmod (|c|w)`$ in $`[0,|c|w)`$ and $`\sigma=d_0\ln 2/\Lambda`$. Then

~~~math
 \begin{gathered}
       z^{tw}=y^{cw},\qquad tw\ll(\ln m)^9,\qquad
       t\,g(z)=c\,g(y)\quad\text{for every labeling},\qquad t\mid I,
       \\ \boxed{\displaystyle
       mF(z)\ge (1-\sigma)\frac{|c|}{t}\Lambda
                         \ge (1-\sigma)\frac{\Lambda}{I}.}           \tag{1}
 \end{gathered}
~~~

Thus one can read the fraction $c/t$ from any integer labeling with $g(y)\ne0$. In particular the scale on the right of (1) is measured by two binary counts and a finite system of integer equations. The only loss is from $`d_0`$ missing positions. We have $\sigma\ll(\ln m)^{12}/m$, and $\sigma=0$ whenever $`|c|w`$ divides $m$.

**Recovery near equality.** If also $m I F(z)\le (1+\epsilon)\Lambda$ with $0\le\epsilon\le 1/4$, then $t=I$, $`|c|=1`$ and

~~~math
           \boxed{\displaystyle
             \max_{1\le j\le m}
             \left|\frac{I f(z^j)}{\Lambda}-\frac jm\right|
                  \ll\sqrt{\epsilon+\sigma}.}                          \tag{2}
~~~

In addition $I f(z^j)\ge (1-O(\epsilon+\sigma))j\Lambda/m$ even for the smallest $j$. Both conclusions hold without prime deletions. The [divergence argument](#the-remaining-divergence-question) shows that if uniform exponential growth fails, equality in (1) is approached at **every fixed integer** $I\ge 101$ with $s$ tending to zero. Thus excluding near equality at a single such integer suffices.

## A finite Tauberian inequality for subadditive sequences

Here is the averaging step on its own. For any sequence $`a_j\ge0`$ on the positive integers satisfying $`a_{i+j}\le a_i+a_j`$, put

~~~math
          F=\frac{\sum_{j=1}^m r^{j-1}a_j}{\sum_{j=1}^m j r^{j-1}},
          \qquad G_k=\frac{2}{k(k-1)}\sum_{j\lt k}a_j
                           \qquad (k\ge2).
~~~

Then for $m\ge2$ and every integer $H\ge m$,

~~~math
                    \boxed{a_H\le H F.}                               \tag{3}
~~~

If $H\ge2m$ and $`a_H\ge(1-\delta)H F`$, $0\le\delta\le1/2$, then

~~~math
              (1-O(\delta))j F\le a_j
                   \le j F+O(\sqrt\delta\,m F)\quad(1\le j\le m).     \tag{4}
~~~

For the upper estimate in (4) we also assume $`a_{i-j}\le a_i+a_j`$ when $i>j\ge1$. Under this assumption the absolute bound $`|a_j-jF|\ll\sqrt\delta\,mF`$ holds already for $H\ge m$ and $1\le j\le m$. The constants are absolute.

Indeed $`a_k\le kG_k`$ by summing $`a_k\le a_j+a_{k-j}`$ over $`1\le j<k`$. Since $`G_{k+1}`$ is a convex combination of $`G_k`$ and $`a_k/k`$, we have $`a_k/k\le G_{k+1}\le G_k`$. Put $`p_j=r^{j-1}`$ for $1\le j\le m$ and $`p_{m+1}=0`$. Summation by parts gives

~~~math
       F=\sum_{k=2}^{m+1}\omega_k G_k,\qquad
       \omega_k=\frac{k(k-1)(p_{k-1}-p_k)}
                              {2\sum_{j=1}^m j p_j}.
~~~

The weights sum to one by taking $`a_j=j`$. Thus $`a_H/H\le G_{H+1}\le G_{m+1}\le F`$ for $H\ge m$, proving (3). This argument works for any nonnegative decreasing weights with positive total. Return to the geometric weights for stability. First suppose $m\ge4$. With $l=\lfloor m/2\rfloor$,

~~~math
        P=\sum_{k\le l}\omega_k\longrightarrow
        \frac{\int_0^{1/2}x^2 e^{-x}\,dx}{2(1-2/e)}>0.05.
~~~

For $m\ge4$ the partial weight is always positive by $`\omega_2>0`$, so it is bounded below by an absolute positive constant. Consequently $`F-G_{m+1}\ge P(G_l-G_{m+1})`$. If $`a_H\ge(1-\delta)HF`$ then $`G_{m+1}\ge(1-\delta)F`$. It follows that $`G_l\le(1+O(\delta))F`$ and hence $`a_k\le (1+O(\delta))kF`$ for every $k\ge l$.

For any $1\le j\le\min(m,H/2)$, take $q=\lfloor H/(2j)\rfloor$ and $D=H-qj\ge H/2$. Thus

~~~math
        (1-\delta)H F\le a_H\le q a_j+D G_l .
~~~

Since $qj\ge H/4$, this gives the relative lower bound of (4) at every such index. For the upper estimate, $`G_{l+1}\le (1+O(\delta))F`$ implies $`\sum_{j\le l}(a_j-jF)_+\ll\delta m^2 F`$ by the lower estimate. For $2\le j\le l$ averaging over all decompositions of $j$ now gives $`a_j\le jF+O(\delta m^2 F/j)`$.

Put $`h=\lceil\sqrt\delta\,m\rceil`$. If $h\le1$ the sum of positive parts gives the upper bound on $[1,l]$. Otherwise use the averaging estimate and the bound for $k\ge l$ at all $j\ge h$. For $`j<h`$ use $`a_j\le a_{h+j}+a_h`$ and those same bounds, which also hold for $h+j>m$ by monotonicity of $`G_k`$. This proves (4) when $H\ge2m$.

For $`m\le H<2m`$ the same upper estimate holds throughout $[1,m]$. If $`H/2<j\le m`$ and $`j<H`$, use $`a_j\ge a_H-a_{H-j}`$ and the upper estimate at $H-j$ to get $`a_j\ge jF-O(\sqrt\delta\,m F)`$. For $j=H$ this follows directly. Hence the **absolute** error $`O(\sqrt\delta\,mF)`$ holds on the full interval for every $H\ge m$.

For $m=2,3$ we have $`\omega_2\gg1`$, so $`a_1=G_2\le(1+O(\delta))F`$ and $`a_k\le k a_1`$ for every $k$. The same division argument gives the lower bound, using $`a_D\le D a_1`$. The case $j>H/2$ again uses the complementary index. For $`1/2<\delta\le1`$ the absolute estimate follows from the elementary bound $`a_j\le12m F`$ proved in (5) below, whose first inequality uses only the two triangle inequalities.

The square root in the absolute error is optimal for general sequences even with both triangle inequalities. Take $`a_j=\max(h,j)`$ with $2\le h\le m/2$. Then $F-1\asymp(h/m)^2$ by summing $h-j$ for $`j<h`$, and $`a_H=H`$ for $H\ge m$. Taking $h\to\infty$ and $h/m\to0$ gives $`a_1-F\asymp h`$ and $\delta=1-1/F\asymp (h/m)^2$.

## The fraction and the table

Put $`f_j=f(z^j)`$ and $M=mF(z)$. The [triangle inequality and symmetry](the-abel-bound-for-two-rows-without-a-prefix-condition.md#repeating-a-small-increase) give $f(ab)\le f(a)+f(b)$ and $f(a^{-1})=f(a)$, so both inequalities needed for (3)–(4) hold for $`a_j=f_j`$. Since $r^{m-1}\ge e^{-1}$ and $`\sum_{j=1}^m j r^{j-1}\le m^2`$,

~~~math
                      \sum_{j=1}^m f_j\le e m M .
~~~

For $l\le m/2$ use $`f_l\le f_j+f_{j+l}`$ for $1\le j\le m-l$. For $l>m/2$ use $`f_l\le f_j+f_{l-j}`$ for $`1\le j<l`$. Averaging gives

~~~math
                      f_l\le 12 M\le0.12\Lambda
                                      \qquad(1\le l\le m)             \tag{5}
~~~

for large $m$. This proves membership in $U$.

By the [common unit argument](the-abel-bound-for-two-rows-without-a-prefix-condition.md#recovering-a-lower-bound-at-every-exponent) the lifts of $y,z$ in one field of degree $d\le m$ are $\xi\theta^k,\zeta\theta^a$ with $k\ge1$, $a\ne0$, $\xi,\zeta$ roots of unity, and $\theta$ a nontorsion unit. Indeed the small-average hypothesis there holds since $\Lambda\le S$. Both exponents have magnitude $O((\ln m)^3)$ since the lifts have absolute logarithmic height times $d$ at most $3s$, while $`d h(\theta)\ge h_m\gg(\ln\ln m/\ln m)^3`$ by the [degree bound](the-second-term-in-the-fourth-root-bound.md). Take $c/t=a/k$ in lowest terms with $t>0$, and $w$ the order of $\zeta^t\xi^{-c}$. The [torsion estimate](the-abel-bound-for-two-rows-without-a-prefix-condition.md#lifting-the-ordinary-set) gives $w\ll(\ln m)^6$.

Put $`R=|c|/t`$, $Q=tw$. Then $z^Q=y^{cw}$, $Q,RQ\ll(\ln m)^9$. For $0\le i\le RQ$ the set $B+y^iB$ lies in $B+B$ plus the sums on at most $i$ extra sites. Hence $f(y^i)\le O(\eta S)+i\ln 2$ by the [ordinary comparison](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support). Here $S\ge\Lambda\ge100mF(z)\gg m(\ln\ln m/\ln m)^3$ by the [Abel lower bound](the-abel-bound-for-two-rows-without-a-prefix-condition.md#a-finite-result-for-ordinary-sets), proving also the stated bound on $\sigma$. Thus every such $y^i$ belongs to $U$. Inverses have the same cost. Applying the product equations inductively along both lists of powers gives $Qg(z)=cw g(y)$, with $g(y^{-1})=-g(y)$. This proves the claimed identity and $t\mid I$.

## The endpoint

Take

~~~math
              H=Q\lfloor m/(RQ)\rfloor,\qquad RH=m-d_0 .
~~~

Then $`z^H=y^{\pm(m-d_0)}`$. Since $`B+y^{m-d_0}B`$ contains $`B_{2m-d_0}`$ and the remaining $`d_0`$ binary positions increase its log size by at most $`d_0\ln 2`$, we have

~~~math
                    f_H\ge\Lambda-d_0\ln 2=(1-\sigma)\Lambda .       \tag{6}
~~~

As $\sigma=o(1)$, (5) rules out $H\le m$. Now (3) gives the exact bound $`f_H\le H F(z)\le M/R`$. In particular $H\ge100(1-\sigma)m>2m$. This proves (1) and $R\le1/99$ for large enough $m$.

If $IM\le(1+\epsilon)\Lambda$, (1) gives $`(1-\sigma)|c| I/t\le 1+\epsilon`$. The factor $`|c| I/t`$ is a positive integer. Thus $`|c|=1`$, $t=I$ and $H F(z)\le IM\le(1+\epsilon)\Lambda$. We have $`f_H\ge(1-\epsilon-\sigma)H F(z)`$ by (6). Apply (4) with $\delta=\epsilon+\sigma$ and use $1-\sigma\le IM/\Lambda\le1+\epsilon$ to get both recovery estimates.

In the special case $y=z^b$, $b\ge1$ integral, we have the exact inequality

~~~math
                   b m F(z)\ge \ln\frac{|B_{2m}|}{|B_m|}.
~~~

This follows immediately from (3) at $H=bm$, **without any sparsity or order condition**. If the left side is at most $1+\epsilon$ times the positive right side, with $0\le\epsilon\le1/4$, (4) gives (2) with $b$ in place of $I$ and $\sigma=0$, under the same unrestricted conditions.

## A denominator detected by one collision

For a version allowing a root of unity, take $T=2^{\lfloor m/6\rfloor}$. Test **all** the fractions $j/q$ with $`1\le j<q\le T`$, retaining unreduced presentations. Whenever

~~~math
             v^q=y^j,\qquad |B+vB|<|B|^2
~~~

for some $`v\in\mathbb F_p^\times`$, record the reduced denominator $q/\gcd(q,j)$. Write $\widetilde Q$ for the least common multiple of the recorded numbers, with empty lcm one. By (5) and $z^{tw}=y^{cw}$ we have $t\mid\widetilde Q$ in (1), using $v=z$ or $z^{-1}$.

The [least common multiple bound (2)](all-rational-powers-detected-by-one-collision.md#one-bound-on-their-least-common-multiple) still holds for $\widetilde Q$ outside the same exceptional primes. Indeed a collision gives $v=a/b$ with $a,b$ nonzero signed sums. The [integer equations (3)](all-rational-powers-detected-by-one-collision.md#the-integer-equations-behind-the-bound) give $q(g(a)-g(b))=j g(y)$, so every recorded denominator divides $I^+$, exactly as there.

If instead one tests only coprime presentations as in the definition of $`Q_*`$ there, we still have $`n\mid Q_*`$ for the largest divisor $n$ of $t$ coprime to $w$. Indeed put $C=cw$. Then $\gcd(C,n)=1$ and $(z^{tw/n})^n=y^C$. If $n>1$, choose $`1\le l<n`$ with $lC=1+an$. The element $v=z^{ltw/n}y^{-a}$ satisfies $v^n=y$. By (5) and $`|a|\ll(\ln m)^9`$ it belongs to $U$, since $`f(y^{-a})\le O(\eta S)+|a|\ln 2`$. Hence there is a collision.

## The remaining divergence question

Fix **any** integer $b\ge1$, for example $b=1$. Restrict to $y=z^b$. Here we only need the order of $y$ to be at least $m$. Write

~~~math
                     D_b=bm F(z)-\Lambda .
~~~

We have proved $`D_b\ge0`$. Uniform exponential growth is equivalent to the following assertion.

> For some fixed $\rho>0$, at all sufficiently large bit lengths and all inputs with $S\le\rho m$ and $y=z^b$ as above, $`D_b`$ tends uniformly to infinity.

In other words, for each constant $A$ the eventual lower bound $`D_b>A`$ suffices. One can require the bound only along an unbounded sequence of bit lengths, at a proportion tending to one of the primes at each such length. No rate of divergence is prescribed. At $b=1$ this uses just the original multiplier $y$ and its first $m$ shifts.

We can prove a positive lower bound. For sufficiently small absolute $\rho>0$,

~~~math
                 D_b(\Lambda+D_b)\gg b^2 f(z)^2\gg b^2.               \tag{7}
~~~

Indeed Cauchy–Davenport gives $`f(z)\ge\ln(2-1/|B|)\ge\ln(3/2)`$ since $`|B|\le e^{\rho m}<p/2`$. Also $f(z)\le S$. Put $`\delta=D_b/(\Lambda+D_b)`$. If $\delta\ge1/2$, use $f(z)\le12mF(z)$ from the first inequality of (5), which holds unconditionally. Otherwise $F(z)\le 2\Lambda/(bm)\le2\rho$. Apply the upper estimate of (4) at $j=1$, which we proved also when $H=m$. Absorb $F(z)$ into $f(z)/2$ and square to get (7). The estimate may decrease with $m$.

To prove the equivalence, a positive exponential rate makes the sparse set of inputs empty for a small enough $\rho$. Conversely suppose uniform exponential growth fails. Fix any $b\ge1$ and take a primitive unit $\alpha$ with every power generating the same field and with $`H_0=\ln M(\alpha)>0`$ arbitrarily small, as in the [simultaneous realization](a-single-integer-from-the-products-of-ordinary-signed-sums.md#realizing-the-same-integer-in-both-tables). Here primitive means primitive in the unit group modulo roots of unity. Use the large-order reductions of $`\beta_0=\alpha^b`$ with $y,z$ the residues of $`\beta_0,\alpha`$. At a positive fraction of the primes of each sufficiently large bit length, with the threshold and fraction allowed to depend on this unit,

~~~math
 \begin{aligned}
          I&=b,\qquad S=mbH_0+\nu\ln m+O(1),
          \\ \Lambda&=mbH_0+O(1),\qquad f_j=jH_0+O(1)
                           \quad(1\le j\le m).
 \end{aligned}                                                       \tag{8}
~~~

Here $\nu$ counts the conjugates of modulus one, and error constants may depend on the fixed unit and $b$. Choose $`bH_0<\min(\rho/2,1/100)`$ with $\rho$ small enough for the table results. All binary partitions through length $2m$ transfer since a nonzero difference has log absolute norm at most $`2mbH_0+O(\ln m)<\ln p`$. The [count including the neutral conjugates (1)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives

~~~math
                  \ln |B_{m+j}|=(m+j)bH_0+\nu\ln m+O(1)
                                    \qquad(0\le j\le m).
~~~

This proves the estimates for $S,\Lambda$ and yields the lower estimate for $`f_j`$ by $`b f_j\ge f(y^j)\ge\ln |B_{m+j}|-S`$. For the upper estimate count two-row sums before reduction. At an embedding $\sigma$ their moduli are at most $2m$ on the unit circle and $`O_{\alpha,b}(\max(1,|\sigma\alpha|)^{bm+j})`$ otherwise by the geometric series. The same norm packing as in the cited count gives log support at most $`(bm+j)H_0+\nu\ln m+O(1)`$. Subtracting $S$ cancels the entire neutral term.

Thus $`m F(z)=mH_0+O(1)`$ and $`0\le D_b=O(1)`$, proving the converse. For $b\ge101$ also $mF(z)\le\Lambda/100$ eventually and $m I F(z)/\Lambda\to1$. First choosing the unit with $`bH_0`$ arbitrarily small and then taking $m$ sufficiently large proves the asserted sharpness of (1).

## Why one cannot always cancel a common factor

Still assuming failure of growth, take $b$ a power of two at least $128$ and let $\xi$ generate the roots of unity of $K=\mathbb Q(\alpha)$. Use $`\beta_0=\xi\alpha^b`$ instead. This unit generates $K$ since a power of it is a positive power of $\alpha$. At its large-order reductions the estimates for $S,\Lambda$ and the upper bound for $`f_j`$ still hold by the same norms and embedding bounds. Thus $M\le\Lambda/100$ eventually. Also $t=b$ since $`z^{b w_0}=y^{w_0}`$ with $`w_0`$ the fixed order of $\xi$, so the table gives $b g(z)=g(y)$ by (5) and the small powers of $y$. In particular $b\mid\widetilde Q$.

Nevertheless **no** fraction with coprime numerator and denominator passes the collision test there, after a vanishing proportion of prime deletions. Indeed the [deletion argument for one fixed unit](all-rational-powers-detected-by-one-collision.md#which-denominators-can-be-missing) lifts any witness to $`\gamma^q=\beta_0^j`$ in $K$ with $\gcd(j,q)=1$. Then $\gamma$ is a unit, and the primitive coordinate at $\alpha$ forces $q\mid b$. Thus $q$ is even and $j$ is odd. The unit $\gamma/\alpha^{bj/q}$ would be a root of unity whose $`q`$th power is $\xi^j$, impossible in the cyclic group of even order generated by $\xi$. This explains why retaining the original equation before reducing its fraction matters.

The inequalities above leave open a uniform bound on the denominators and the divergence of $`D_b`$.
