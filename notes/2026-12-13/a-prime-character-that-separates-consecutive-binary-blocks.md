# A prime character that separates consecutive binary blocks

Let $p$ be prime, $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$, and let $x\in\mathbb F_p^\times$ have order at least $\lceil\log_2p\rceil$. A reading permutes $1,x,\ldots,x^{a-1}$ and gives the sum on the chosen sites of an unknown binary word. Write $K$ for the least number of readings recovering every word. The following test takes place in the original cyclic group. Put $`\|y/p\|=\mathop{\mathrm{dist}}([y]_p/p,\mathbb Z)`$, using any integer representative. If
```math
      \left\|\frac t p\right\| >
             \sum_{j=1}^{m-1}\left\|\frac{t x^{-kj}}p\right\|          \tag{1}
```
for one $t\in\mathbb F_p$, all binary sums on $1,x^k,\ldots,x^{(m-1)k}$ are distinct. Indeed normalize any proposed signed relation by its highest nonzero term. The circle triangle inequality contradicts (1). When $a=km$, cyclically rotating every full $k$-site block in $k$ rows recovers the $k$ separate lane sums. Test (1) then proves complete recovery.

There is also a restriction on every design that permutes only within fixed consecutive blocks of width $b$. Consider words that are constant inside each complete block and zero elsewhere. Every row reads $(1+x+\cdots+x^{b-1})\sum_j c_j x^{bj}$ on these words. Thus however many rows are allowed, the scalar stride-$`b`$ sums must already distinguish the block bits. For full blocks this condition suffices with $b$ cyclic rotations. [Rotations of the original prime-field powers](recovering-every-subset-by-permuting-one-prime-power-list.md#rotations-in-full-blocks-and-at-the-two-possible-ends)

## A sufficient condition using several expanding conjugates

Fix an algebraic unit $\alpha$ of degree $d$ and consider reductions $x$ of its minimal polynomial $f$ at growing primes. Suppose there is a real-valued additive functional $L$ on $\mathbb Q(\alpha)$ with $L(1)=1$ and
```math
                        \sum_{j\ge1}|L(\alpha^{-kj})|<1.                \tag{2}
```
It suffices to take $L$ to be rational-linear. Condition (2) implies (1) for some $t$ at every sufficiently large reduction, uniformly for all $m\le a$.

One way to build $L$ is to choose distinct inverse images $z_i=\sigma_i(\alpha)^{-k}$ of modulus below one, with the set closed under complex conjugation. Take weights $c_i$ so $s_j=\sum_i c_i z_i^j$ satisfies $s_0=1$ and $s_1=\cdots=s_{b-1}=0$, where $b$ is the number of chosen images. The Vandermonde system has a unique solution with conjugate weights at conjugate images. Then $L(y)=\sum_i c_i\sigma_i(y)$ is real-valued if the embeddings themselves have been chosen in conjugate pairs or are real. When distinct complex embeddings give the same real $z_i$, use their averaged real parts. With $P(T)=\prod_i(1-z_iT)$ we have
```math
       \sum_{j\ge0}s_jT^j=1-\frac{[T^b]P(T)\,T^b}{P(T)}.
```
Indeed multiplying the left side by $P$ gives a polynomial of degree at most $b-1$, and its first $b$ coefficients are those of $P$. Hence a sufficient condition is
```math
       \sum_{j\ge0}\left|[T^j]\frac1{P(T)}\right|
                    < \frac1{\prod_i|z_i|}.                             \tag{3}
```
The right side is the product of the selected expanding moduli for the stride. The left side measures cancellation among the conjugate powers. Other weights may also satisfy (2). For example, for two opposite real inverse images with absolute values $A\ge B$, the left side in (3) is $1/((1-A)(1+B))$. Partial fractions give coefficients of one sign, up to alternating signs if the negative image has the larger modulus. Thus if the two expanding moduli are $r\le s$, the simple sufficient inequality is $(r-1)(s+1)>1$.

## Obtaining an actual modular character

In the torus $\mathbb R^d/\mathbb Z^d$ consider $v_t=t(1,x,\ldots,x^{d-1})/p$ for $t\in\mathbb F_p$, represented coordinatewise. There exists $c_f>0$ such that averaging exponentials over these $p$ points exactly integrates every integer frequency vector $h$ with $`\|h\|_\infty<B=\lfloor c_f p^{1/d}\rfloor`$. In fact if $h$ is nonzero, $h(\alpha)=\sum_{i<d}h_i\alpha^i$ has nonzero integer norm of modulus $`\le C_f\|h\|_\infty^d`$. Choosing $c_f$ small makes this less than $p$, ruling out $h(x)=0$ by the resultant.

Every point $\theta$ of the torus is within coordinatewise circle distance $O_d(B^{-1/2})$ of some $v_t$. Use the Fejér kernel $F_B(u)=B^{-1}|\sum_{n=0}^{B-1}e^{2\pi inu}|^2$, which has mean one and frequencies strictly below $B$. The average over $t$ of $\prod_i F_B((v_t)_i-\theta_i)$ is one, as is the average of every product omitting one coordinate. If every $t$ has some coordinate at distance at least $\delta$, then use $F_B(u)\le1/(4B\delta^2)$ on that coordinate and sum over coordinates. This would bound the complete average by $d/(4B\delta^2)$, impossible for $\delta>\sqrt{d/(4B)}$.

Apply this to $\theta_i=L(\alpha^i)/4$ modulo one, $0\le i<d$. Negative powers $\alpha^{-kj}$ have integral coordinates in the original power basis since $\alpha$ is a unit. The one-norms of these coordinates are at most $C_{f,k}^{j+1}$ by iterating the fixed integral inverse companion matrix. On $j\le a=O(\ln\ln p)$, the total error in evaluating all these phases is $o(1)$ because $B^{-1/2}=O_f(p^{-1/(2d)})$. Consequently $`\|t/p\|\ge1/4-o(1)`$ while the right side of (1) is at most $\frac14\sum_{j\ge1}|L(\alpha^{-kj})|+o(1)$. This proves (1) for the claimed single character.

## Incomplete final blocks

Suppose the stride-$`k`$ binary sums at $\alpha$ are distinct at every width. The same $k$ cyclic readings suffice at every width if
```math
           (1-\alpha^b)/(1-\alpha^k)\notin\mathbb Z[\alpha]
                           \qquad(1\le b\lt k).                            \tag{4}
```
Indeed take all full blocks followed by a block of length $b$ and rotate within each according to its own length. If two words agree in every reading, subtract $\alpha$ times reading $t$ from reading $t+1$. With $\ell$ full blocks one obtains
```math
             (1-\alpha^k)U_i=-\alpha^{k\ell}(1-\alpha^b)e_j,
 \qquad i=k-1-t,\quad j=(b-1-t)\bmod b,\quad 0\le t\lt k-1,
```
where $U_i$ is the signed lane sum and $`e_j\in\{-1,0,1\}`$ is the difference of singleton bits. Condition (4) forces every visited $e_j$ to vanish since $\alpha$ is a unit. These $k-1$ differences visit the entire short block. They then clear all but one full lane, and any one original row clears the last. For widths smaller than $k$ the rotations of the single shorter block recover it directly. On the prime schedule all equalities of original signed rows lift to $\alpha$ once $p$ is sufficiently large, by the fixed-source bound $a^d M(f)^{a-1}<p$ on their nonzero norms. [Short-block rotation and fixed-source transfer](recovering-every-subset-by-permuting-one-prime-power-list.md#rotations-in-full-blocks-and-at-the-two-possible-ends)

## Two quartics with different answers to the capacity test

Take
```math
          f_c(T)=T^4-T^3+cT^2+T+1,\qquad c\in\{0,1\}.
```
Let $r>1$ be the unique solution of $r+1/r-r/(r-1)^2=c$. The left side increases strictly for $r>1$. For $c=0$ the solution lies between $15/8$ and $19/10$, and for $c=1$ between $2$ and $9/4$. Direct multiplication gives the two real quadratic factors
```math
                (T^2-rT/(r-1)+r)(T^2+T/(r-1)+1/r).
```
Both discriminants are strictly negative in these intervals. Thus the roots form two conjugate pairs, of moduli $\sqrt r$ and $1/\sqrt r$, and $M(f_c)=r$. The polynomials are irreducible over $\mathbb Q$ because a proper rational factor would have to be one whole conjugate pair and would have nonintegral constant term. For $c=0$, $r\in(1,2)$, and for $c=1$, $r\in(2,9/4)$.

At $c=0$, write $z$ for one expanding root. Its real part is $r/(2(r-1))$. Thus
```math
      |\mathop{\mathrm{Re}} z^{-2}|=
        \left|\frac{1}{2(r-1)^2}-\frac1r\right|<\frac18,\qquad
                         |z^{-2}|<\frac8{15}.
```
The difference inside the absolute value decreases on this interval, as its derivative is $-1/(r-1)^3+1/r^2<0$. At the endpoints its values lie strictly between zero and $1/8$. Taking $`L(y)=\mathop{\mathrm{Re}}\sigma(y)`$ at this root, the sum in (2) for $k=2$ is at most $1/8+64/105<1$. The ending condition (4) holds because $|f_0(-1)|=2$, so $1+\alpha$ has no inverse in its integral order. On the other hand $f_0$ itself is ternary and gives a collision in every single reading at width at least five. Consequently **exactly two readings** are needed at every sufficiently large eligible reduction. This attains $\lceil\ln2/\ln M(f_0)\rceil=2$ even though none of the four conjugates or their inverses has square of modulus at least two.

At $c=1$, the expanding modulus already has square $r>2$, so two readings suffice by the usual leading-term bound including the short end. Once again $f_1$ is ternary, so one reading fails. Here **exactly two readings** are needed although $\lceil\ln2/\ln M(f_1)\rceil=1$. A determinant large enough to meet the counting threshold therefore does not guarantee decoding. [Single-conjugate criterion at every width](recovering-every-subset-by-permuting-one-prime-power-list.md#rotations-in-full-blocks-and-at-the-two-possible-ends)

## Two different real embeddings together give the exact count

Take $f(T)=T^6-T^5-T^4+T^3-1$ and let $\alpha$ be a root. The polynomial is irreducible modulo three. Indeed the remainders of $T^9-T$ and $T^{27}-T$ modulo $f$ are $-T^3+T^2+T-1$ and $T^5+T^4-T^3-T^2+1$, each coprime to $f$. The remainder of $T^{729}-T$ is zero. Sign changes give two real roots $\beta_+\in(1.3931,1.3932)$ and $\beta_-\in(-1.1449,-1.1448)$. The remaining roots lie within $1/1000$ of $0.775+0.666i$, $-0.399+0.664i$ and their conjugates. To check the disks with rational arithmetic, expand $f(w+v)=\sum h_i v^i$ at either center. Direct substitution gives $|h_0|<3/1000$, $|h_1|>5$ and $|h_i|<16$ for $i\ge2$. On the boundary the linear term dominates all other terms, so each disk contains one root. It follows that $\sqrt{2}<M(f)<2$. Every conjugate and inverse conjugate has modulus strictly below $\sqrt{2}$.

Set $A=\beta_+^{-2}$ and $B=\beta_-^{-2}$. Use the two real embeddings to define $L=c\sigma_+-(c-1)\sigma_-$, with $c=(1-(A/B)^3)^{-1}$. Then $s_j=L(\alpha^{-2j})=c A^j-(c-1)B^j$ is positive for $j=1,2$, zero for $j=3$, and negative thereafter. The exact sum in (2) is
```math
 c(A+A^2)-(c-1)(B+B^2)+(c-1)\frac{B^4}{1-B}-c\frac{A^4}{1-A}.
```
It is less than $97/100$. For a rational check use $0.5151<A<0.5154$ and $0.7628<B<0.7631$ in the displayed expression, bounding $c$ between $1/(1-(0.5151/0.7631)^3)$ and $1/(1-(0.5154/0.7628)^3)$. Thus a single modular character separates all stride-two sums. Each real embedding used alone has $\sum_{j\ge1}|\sigma_\pm(\alpha^{-2j})|>1$.

When the final block has one site and its difference bit is nonzero, the two readings would imply $(1+\alpha)U=\pm\alpha^{2\ell}$ for a signed full-lane sum $U$. Evaluation at $\beta_-<-1$ gives the impossible inequality
```math
 \frac1{|1+\beta_-|}\le\sum_{j=1}^{\ell}|\beta_-|^{-2j}
                     <\frac1{|\beta_-|^2-1}.
```
Hence the last bit and both full lanes are recovered. The ternary polynomial $f$ itself rules out a single reading at width at least seven. Exactly two readings suffice at all sufficiently large eligible reductions, attaining $\lceil\ln2/\ln M(f)\rceil=2$.
