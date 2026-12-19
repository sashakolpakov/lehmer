# Intersections at the first crossing of a binary rate

Consider the first width where the log number of binary sums per site falls to or below a fixed threshold. At that width a $`k`$th root still above threshold must lose at least a fraction $1/(2k-1)$ of the log support, up to a vanishing error, counting the loss on doubling the word. The estimates below also control every prefix at the common root of a list of strides.

If uniform growth fails, a narrower family of tests still detects the failure. For a dense set of fixed thresholds one may require the first crossing to be **exactly the prime bit length** $n$. All the other powers of the common root up to the original power must already have crossed by $\psi(n)$, for any prescribed $\psi(n)\to\infty$. For a $`k`$th root the threshold divided by $k$ must still be uncrossed at width $n-1$.

## The finite counts

For a nonzero scalar in a field write

~~~math
 B_t(z)=\left\{\sum_{i=0}^{t-1} e_i z^i:e_i\in\{0,1\}\right\},
 \qquad S_t(z)=\ln |B_t(z)|,
 \qquad M_z(c)=\min\{t\ge1:S_t(z)\le ct\},
~~~

using infinity for an empty minimum. Fix $y$ and a width $m$. Put

~~~math
 \begin{aligned}
 A&=B_m(y), & S&=S_m(y), & s&=S/m,
 \\ Q&=2S-S_{2m}(y), & R&=\ln|3A|-S,
 &D(x)&=S-\ln\max_b |A\cap(b+x\cdot A)|.
 \end{aligned}
~~~

Here $3A=A+A+A$, the dot denotes scalar multiplication, and $x$ is nonzero. All three losses are nonnegative.

**Theorem 1.** For any $x^k=y$, $k\ge2$, put

~~~math
                    J=(k-1)D(x)+kR .
~~~

Then for every $0\le t\le km$,

~~~math
 \boxed{\displaystyle
  -Q-2J\le S_t(x)-\frac{tS}{km}
                       \le Q+\left(2+\frac{t}{km}\right)J .}           \tag{1}
~~~

In particular if $m=M_y(\eta)\ge2$, then

~~~math
 \begin{aligned}
  M_x(\eta/k)&\ge m,
  \\ M_x(\eta)\ge m\quad&\Longrightarrow\quad
       Q+(2+1/k)J>(1-1/k)\eta(m-1).
 \end{aligned} \tag{2}
~~~

Indeed $S_t(y)\le S_{kt}(x)\le kS_t(x)$ by inserting zeros and concatenating. This gives the first line. For the second apply (1) at $m-1$ with $s\le\eta$.

### A common root

Take positive integers $k_1,\ldots,k_r\ge2$ with lcm $L$, and suppose $\gamma^L=y$. Write $x_i=\gamma^{L/k_i}$, $l_0=1$ and $l_i=\mathop{\rm lcm}(k_1,\ldots,k_i)$. Formula (1) holds with $x=\gamma$, $k=L$ and

~~~math
       J=(2L-1)R+\sum_{i=1}^r
                   \left(\frac L{l_{i-1}}-\frac L{l_i}\right) D(x_i).   \tag{3}
~~~

Any ordering is allowed. For pairwise coprime strides one can start with arbitrary $x_i^{k_i}=y$. Indeed choose integers $b_i$ with $\sum b_i L/k_i=1$ and take $\gamma=\prod x_i^{b_i}$. Raising this to $L/k_j$ gives $x_j$ by replacing the other roots' full powers by $y$.

For $1\le j\le L$ and $t\le m$ the mask of multiples of $j$ gives

~~~math
          S_t(\gamma^j)\le \frac jL st+Q+(2+jt/(Lm))J .               \tag{4}
~~~

Thus if $m=M_y(\eta)$, every $1\le j<L$ has crossed $\eta$ by any positive integer $t\le m$ with $t\ge L(Q+3J)/\eta$. When $j\mid L$, $j<L$ and $1\le t<m$, the opposite bound $S_t(\gamma^j)>(j/L)\eta t$ follows from (2).

### Counting along a tree

Write $P=Lm$, $G=B_P(\gamma)=\sum_{v=0}^{L-1}\gamma^v\cdot A$. We first show

~~~math
                           \ln |G+A|\le S+J.                           \tag{5}
~~~

Use the graph on $0,\ldots,L-1$ with an edge whenever the ordinary difference is $L/k_i$ for an allowed stride. With just the first $i$ strides there are $L/l_i$ components. In fact the corresponding steps modulo $L$ generate the subgroup of multiples of $L/l_i$, and a wrapped step is replaced by $k_i-1$ ordinary steps in the other direction. Add edges in stride order, keeping only those joining different components. The tree obtained has exactly $L/l_{i-1}-L/l_i$ edges from stride $i$.

Write $A_v=\gamma^v\cdot A$. For each edge $u<v$ of stride $i$ choose a translate of $A_v$ meeting $A_u$ in a set $T_{uv}$ of size $\exp(S-D(x_i))$. For every element of $G+A$ fix a representation by one element of $A_v$ at each vertex, with a second summand at vertex zero. Independently choose $t_{uv}\in T_{uv}$, add it at $u$ and subtract it at $v$. The vector of vertex totals determines the original element by summing. With its fixed representation known, successive leaf removal recovers every edge choice.

The possible totals at vertex $v$ lie in a translate of $(1+\deg v+\mathbf 1_{v=0})A_v$, since $-A_v$ is a translate of $A_v$. For $a\ge1$ we have $\ln|aA|\le S+(a-1)R$. Indeed for a fixed representation $d+b+c$ in $(a-1)A+A+A$, sending it and $w\in A$ to $(d+w,b+c-w)$ gives an injection into $aA\times(A+A-A)$. This proves the claim by induction. The extra summands at the vertices total $2L-1$, giving (5) with (3) after dividing by the numbers of edge choices. For one stride the tree is a path starting at zero. Every vertex total uses at most three summands, so the total cost is at most $LR$ as in Theorem 1.

### Moving a cut and doubling the prefix length

Write $g_t=S_t(\gamma)$. For $0\le t\le P$ use the last $t$ positions of $G$ and the first $t$ positions of $y^m\cdot G$, with binary sets $W,W'$ respectively. They have sizes $e^{g_t}$ and $|W+W'|=e^{g_{2t}}$. Twice applying the Ruzsa triangle inequality gives

~~~math
 |A+y^m\cdot A|\,|W|\,|W'|
   \le |A-W|\,|W+W'|\,|W'-y^m\cdot A|.
~~~

For the first application fix a representation of each total $a+b$ and send it and $w\in W$ to $(a-w,w+b)$. Apply the same injection to the second sum with the roles reversed and $W'$ as intermediate set. Each outside factor on the right is at most $|G+A|$ by complementation. Thus

~~~math
                     2g_t\le g_{2t}+Q+2J .
~~~

Put $h_t=g_t-tg_P/P$. For $0\le t<P$ we have $2h_t\le h_{2t\bmod P}+Q+2J$, since $g_{2t}\le g_P+g_{2t-P}$ when $2t\ge P$. Taking the maximum gives $h_t\le Q+2J$ throughout. Concatenation gives $h_t+h_{P-t}\ge0$, and $S\le g_P\le S+J$ by (5). This proves (1) and its common-root version.

## A stronger bound at every stride

Take $p$ an odd prime, $m\le n=\lceil\log_2 p\rceil$, $y$ of order at least $m$, and $x^k=y$ with $k\ge2$. Suppose $m=M_y(\eta)$ and $M_x(\eta)\ge m$. For sufficiently small $\eta>0$ put $T=\ln(1/\eta)$, $E=\ln(2+T)/(1+T)$. For every integer $a\ge2$ put $Q_a=aS-S_{am}(y)$. Then

~~~math
 \boxed{\displaystyle
       (ka-1)D(x)+Q_a\ge (a-1)S-O\big(ak E Q+(a+k) E S\big).}          \tag{6}
~~~

The implied constant is absolute, with no restriction on $am$ or $km$. In particular $D(x)+Q\ge(1/(2k-1)-O(E))S$, giving a third up to the error for a square root. If $Q_a=o(S)$ for every fixed $a$ along a sequence with $\eta\to0$, then $D(x)\ge(1-o(1))S/k$ even for varying $k$ with $kE=O(1)$. Indeed divide (6) by $aS$ and use $Q=Q_2=o(S)$. For fixed $a$, the lower limit of $kD(x)/S$ is at least $1-O(1/a)$, and then $a$ may tend to infinity.

### Comparing increments of the same length

Use blocks of $m$ sites. Put $W_i=B_{im}(x)$, $G_i=S_{im}(x)$ and $R_i=\ln|3W_i|-G_i$ for $i\ge1$. For any nonzero dilate $W$ of $W_i$ and any finite sets $C,F$,

~~~math
        |C+W+F|\,|W|\le |C+2W|\,|W+F|
                        \le e^{R_i}|C+W|\,|W+F| .
~~~

For the first inequality fix a representation $c+w+f$ and send it and $w'\in W$ to $(c+w-w',w'+f)$, using that $W-W$ is a translate of $2W$. For the second send a fixed representation $c+w_1+w_2$ and $w'\in W$ to $(c+w',w_1+w_2-w')$. In particular $R_i\le2iR_1$. Indeed $W_i$ is the sum of $i$ dilates of $W_1$, and we can increase each summand to three copies in two steps, paying at most $R_1$ per step in log size.

For $u\ge i\ge1$ and $h\ge1$, take $C$ on the first $u-i$ blocks, $W$ on the next $i$, and $F$ on the following $h$. This gives

~~~math
             G_{u+h}-G_u\le G_{i+h}-G_i+R_i .
~~~

To pass from $k$ blocks to $ka$, write $k(a-1)=q(k-1)+r$ with $0\le r<k-1$. Each of the $q$ full increments of length $k-1$ costs at most $G_k-G_1+R_1$ by taking $i=1$.

For $r>0$ compare the final increment of length $r$ to each cyclic run of $r$ terms of the list

~~~math
                     G_2-G_1,\ldots,G_k-G_{k-1}.
~~~

For a run starting with $G_{i+1}-G_i$ that stays within the list, the preceding inequality bounds the final increment by the run sum plus $R_i$. If the run wraps, split the final increment into the same two lengths and apply the inequality at $i$ and then at $1$. In either case the error is at most $2kR_1$. Average over the $k-1$ starts. Each term occurs $r$ times, so the final increment costs at most $r(G_k-G_1)/(k-1)+2kR_1$. This bound also suffices for $r=0$.

Since $B_{am}(y)$ is a mask in $W_{ka}$, the result is

~~~math
   aS-Q_a\le G_{ka}\le
       \frac{ka-1}{k-1}G_k-\frac{k(a-1)}{k-1}G_1+(q+2k)R_1 .
~~~

By the path bound (5), $G_k\le S+(k-1)D(x)+kR$. The two crossing hypotheses give $G_1>\eta(m-1)\ge S-\eta$, since $m\ge2$ for small $\eta$. Substituting and using $q\le2(a-1)$ gives

~~~math
 (ka-1)D(x)+Q_a\ge (a-1)S-2akR-2a\eta-2(a+k)R_1 .
~~~

### The two digit estimates use only width $m$

At any multiplier of order at least $m$ and rate $\rho\le C_0\eta$ for a fixed absolute $C_0$, the [native comparison (7)–(8)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#choosing-a-small-native-model) gives a lift with log count $S_0$, excess $X$ and modular two-block loss $`Q_*`$ satisfying $S_0-m\rho\ll EX$, $`X\ll Q_*`$. Here the error factor at $\rho$ is $O(E)$ after shrinking the absolute cutoff on $\eta$. The [digit bound (13)](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) at this lift gives a log count at digits zero through three of at most $S_0+O(EX)$. Reduction can only decrease that count. Applying this first at $y$ gives $R\ll EQ$.

If $kD(x)\ge S$, (6) follows from $Q_a\ge0$. If $k E Q\ge S$ the error in (6) already covers the right side. In the remaining case

~~~math
                G_1\le G_k\le S+(k-1)D(x)+kR\ll S.
~~~

Hence $G_1/m\le C_0\eta$ with an absolute $C_0$ independent of $k$. Also $x$ has order at least $m$ because $x^k=y$. The same digit estimate at $x$ now gives $R_1\ll E(2G_1-G_2)\le E G_1\ll E S$. Since $S\ge\ln 2$ absorbs the $O(a\eta)$ error into $O(a E S)$, this proves (6).

## How small a class of first crossings still suffices

Fix a sufficiently small absolute $\eta_0>0$. Prescribe **any** positive function $\psi(n)\to\infty$ and put $f(n)=\min(\psi(n),\ln n)$. Consider the following test at $0<\eta<\eta_0$ for integers $K\ge2$, $L=\mathop{\rm lcm}(1,\ldots,K)$. Seek a prime $p$ of bit length $n\ge K$, a nonzero $\gamma$ and $y=\gamma^L$ of order at least $n$. Use $m=n$ and define a single loss for the whole list by

~~~math
 D_* = S-\ln\max_{b_1,\ldots,b_{L-1}}
        \left|\{u\in A:b_j+\gamma^j u\in A\text{ for every }1\le j\lt L\}\right|.
~~~

In particular $`D(\gamma^j)\le D_*`$ for every $1\le j<L$. Require an even integer $0\le r\le f(n)$ with

~~~math
 \begin{aligned}
  &M_y(\eta)=n,\qquad S_n(y)<\eta n,
  \\ &S_t(\gamma^j)\lt t\eta\text{ for some }1\le t\le f(n)
                                       \quad(1\le j\lt L),
  \\ &R,\ D_*,\ |Q-r\ln n|\le f(n),
  \\ &\left|S_t(\gamma^j)-\frac{jt}{L}\eta
                   -r\left(\ln t-\frac{jt}{Ln}\ln n\right)\right|< f(n)
                                \quad(1\le j\le L,\ 1\le t\le n).
 \end{aligned}                                                        \tag{7}
~~~

In particular $M_{\gamma^{L/k}}(\eta/k)\ge n$ for every $k\mid L$ with $k\ge2$ by (2). Given the first crossing at $y$, the bounds on $`R,D_*,Q`$ in (7) imply by (4) that the lower powers cross by $O_{K,\eta}(f(n)\ln n)$ for large $n$. Here we also impose the shorter bound and all the individual counts. All the inputs to these inequalities are finite counts at the stated prime.

**Theorem 2.** If the infimum $h$ of the log Mahler measures of nontorsion algebraic units is zero, then on a dense countable intersection of open subsets of $(0,\eta_0)$ the test (7) succeeds for **every** $K$, at arbitrarily large $n$. Conversely, even one fixed $\eta$ with successes at unbounded $K$ implies $h=0$.

For the converse take any fixed $k\ge2$, which divides $L$ eventually. We have $S>\eta(n-1)$ and $D(\gamma^{L/k})+Q\le (2+\ln n) f(n)=o(n)$. Consequently the loss is less than $\min(S/2,(\ln p)/k)$ eventually. The [simultaneous height bound (3)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#a-consequence-for-all-strides-on-the-same-word) gives $kh<\eta$. This holds for every fixed $k$.

### Realizing all the prefix counts

Suppose $h=0$. Fix $K$ and any lower cutoff $N$ on $n$. Take a nontorsion algebraic unit $\delta$ of least degree subject to an arbitrarily small upper bound on its positive log measure $H(\delta)$. Its positive powers all retain degree by the [norm argument](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#filling-the-fixed-interval-at-every-stride-below-the-cutoff). Thus as $\delta$ varies and $b$ runs through the positive integers, the values

~~~math
         \theta=LbH(\delta)=H(\beta),\qquad
              \alpha=\delta^b,\quad \beta=\alpha^L
~~~

are dense in $(0,\eta_0)$ after restriction to this interval, by taking the mesh $LH(\delta)$ arbitrarily small.

Fix one choice of $\alpha,\beta$ and let $r$ count the conjugates of $\delta$ of modulus one. They occur in nonreal pairs. Each $\alpha^j$, $1\le j\le L$, has exactly $r$ such conjugates, since the degree is unchanged. We have, with constants allowed to depend on this fixed choice and $L$,

~~~math
     S_t(\alpha^j)=\frac{jt}L\theta+r\ln t+O(1)
                              \qquad(1\le j\le L,\ t\ge1).             \tag{8}
~~~

For the lower bound apply [the radial estimate (1)](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md) with stride one in the native order of $\alpha^j$ and cardinality $\lfloor t/2\rfloor$, taking $\eta_0\le10^{-10}$. At sufficiently large $t$ only the modulus-one factors in that product still vary with $t$. The remaining finite range is absorbed in the constant.

For the upper bound, at an embedding $\sigma$ put $z=\sigma(\alpha^j)$. By geometric summation the coordinate radius of the binary set is at most a fixed constant times $|z|^t$ when $|z|>1$, $t$ when $|z|=1$, and one otherwise. The product of these radii without the constants, counting complex pairs twice, is $V=\exp(jt\theta/L)t^r$. After scaling by their reciprocals, distinct readings differ by at least $V^{-1/\deg\delta}$ in the maximum norm by the integral norm. Packing disjoint balls of half that radius gives $O(V)$ readings in real dimension $\deg\delta$. For $j=L$, the same bound holds for $3B_t(\beta)$ and every $B_t(\beta)-\alpha^i\cdot B_t(\beta)$ with $1\le i<L$. These are sets of algebraic integers in the same field with the same radius bounds up to fixed factors.

For every sufficiently large $n$ there is a prime of exactly $n$ bits at which $\delta$ reduces to a scalar. The [prime-ideal construction](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#a-uniform-construction-in-the-other-direction) applies with a fixed field. In detail the fixed-field prime ideal theorem gives degree-one primes in every sufficiently large dyadic interval, and a nonzero binary difference through $2n$ at any $\alpha^j$, $1\le j\le L$, has absolute norm at most $(2n)^{\deg\delta}\exp(2n\theta)<p$. Thus all these binary partitions are preserved. Write $\gamma,y$ for the reductions of $\alpha,\beta$ respectively. The order of $y$ is at least $n$. Estimate (8) holds through $2n$ after reduction, so $Q=r\ln n+O(1)$ and $R=O(1)$ at $m=n$.

Moreover $`D_*=O(1)`$. Indeed there are $|A|^L$ tuples $(u,v_1,\ldots,v_{L-1})$ in $A^L$. The vector $(v_i-\gamma^i u)_{1\le i<L}$ takes at most $O(|A|^{L-1})$ values, by reducing the difference sets just bounded and using (8). In the largest fiber, $u$ determines the tuple. This proves the asserted bound on the simultaneous loss.

### Choosing the first crossing

By the [ordinary binary lower bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums), $S_t(\beta)\ge t\theta$ at every positive integer $t$. In fact this is strict. The product of the moduli of the expanding conjugates is an algebraic unit, by pairing complex conjugates and taking absolute values at real ones. No positive power of this number greater than one is a rational integer, whereas $\exp(S_t(\beta))$ is an integer.

Choose a fixed width $w$ with $S_w(\alpha^j)<w\theta$ simultaneously for every $1\le j<L$, by (8). Whenever the first native crossing at $\beta$ occurs at $n\ge2$, monotonicity of the support gives

~~~math
  \eta(n-1)< S_n(\beta)\le n\eta,\qquad
                   n(\eta-\theta)=r\ln n+O(1).
~~~

Substituting this in (8) gives the last line of (7) with a bounded error, uniformly through $t=n$ and over $\theta<\eta<\eta_0$ having that crossing. Choose $M>N+K$ so large that the reduction works for all $n\ge M$ and $f(n)$ exceeds $w,r$ and every fixed error bound above. The interval

~~~math
           \theta<\eta<\min\left(\eta_0,
                         \min_{1\le t\lt M}S_t(\beta)/t\right)
~~~

is nonempty. Remove the countably many endpoints $S_t(\beta)/t$ with $t\ge M$. Every remaining $\eta$ has a finite first crossing $n\ge M$ at $\beta$ by (8), with a strict inequality there. Use the prime constructed at this $n$. All earlier rates agree with the native ones and every lower power has crossed strictly by $w$. This proves (7).

For fixed $K,N$, the union of the sets of successful thresholds over all inputs with $n\ge N$ is open, since all the tests depending on $\eta$ use strict inequalities. It is dense by the density of the left endpoints $\theta$. Intersect over $K,N$ and apply the Baire category theorem. This proves Theorem 2.

Consequently, excluding (7) on any nonempty open interval of thresholds, even at a single fixed $K$ and only for sufficiently large $n$, would prove [uniform exponential growth](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). The bound (6) excludes late crossings of the root itself when the losses there are small. Excluding the long interval between its two threshold crossings remains open.
