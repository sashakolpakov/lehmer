# A Brunn–Minkowski deficit for interleaved binary powers

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x$ of order at least $n$ modulo $p$. Write
~~~math
 Y_q=\#\left\{\sum_{i=0}^{n-1} b_i x^{qi}\bmod p:b_i\in\{0,1\}\right\},
 \qquad a=\frac{\ln Y_1}{n},\qquad
 D_q=\ln\frac{Y_1^q}{Y_q}.
~~~
Cutting into consecutive blocks gives $D_q\ge0$. Here all counts use ordinary binary digits. The [stride problem](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums) asks whether some fixed $q\ge2$ gives $D_q\ge\ln Y_1$ uniformly.

For sufficiently small $a$, there is an integer $k\ge1$ specified below and a nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$, with
~~~math
         d=\deg\alpha\le k\ll \frac{na}{\ln(1/a)},
                 \qquad \ln M(\alpha)\ll a.
~~~
Simultaneously for all $2\le q\le n$, putting $e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$ and $`l_q=\min\{d/e_q,\lfloor n/q\rfloor\}`$, we have
~~~math
 \boxed{\displaystyle
       D_q\ge q\left(\left(\frac{\ln2}{3}-\frac1{100}\right)k
              +\frac{\ln2}{3}\,l_q(\log_2 q-1)\right).}              \tag{1}
~~~
Also
~~~math
          \ln Y_q\le\left\lceil\frac{q}{e_q}\right\rceil
                                     (\ln Y_1+k/100).                 \tag{2}
~~~
Consequently a violation $Y_q>Y_1^{q-1}$ for sufficiently large $q$ requires
~~~math
    e_q=1,\qquad
    \left(\frac{\ln2}{3}-\frac1{100}\right)qk
       +\frac{\ln2}{3}\,qd(\log_2q-1)<\ln Y_1.                       \tag{3}
~~~
The saving in (1) charges the dimension at each level of a binary tree of interleaved supports. It applies even when the modular signed relations on the original word span the whole rational space.

## Addition with independent binary steps

Let $X,Y$ be nonempty finite subsets of an abelian group. Assume their sum $Z=X+Y$ can be written
~~~math
           Z=W+\sum_{i=1}^j\{0,v_i\}
~~~
where the $v_i$ generate a free abelian group $L$ of rank $j$. For $0<\theta<1$ let $h(\theta)=-\theta\ln\theta-(1-\theta)\ln(1-\theta)$. Then
~~~math
 \ln|Z|\ge\theta\ln|X|+(1-\theta)\ln|Y|
                         +j\big(h(\theta)-\ln(3/2)\big).             \tag{4}
~~~

The case $j=0$ follows by translation. Otherwise partition each set by cosets of $L$, and write $X_i,Y_i,Z_i$ for the fibers in a coset $i$, each identified by translation with a subset of $\mathbb Z^j$ in the given basis. Every nonempty $Z_i$ is a union of translates of $`\{0,1\}^j`$. On each line in any coordinate direction its occupied runs therefore have length at least two. Adding $`\{0,1\}`$ in that direction increases the cardinality by a factor at most $3/2$. The set remains a union of translates of the original cube. Thus
~~~math
                   |Z_i+\{0,1\}^j|\le (3/2)^j|Z_i|.
~~~
For nonempty $X_i,Y_l$, apply the classical Brunn–Minkowski inequality in $\mathbb R^j$ to $X_i+[0,1)^j$ and $Y_l+[0,1)^j$. Their sum has volume at most $`|Z_{i+l}+\{0,1\}^j|`$ since $X_i+Y_l$ lies in one translate of $Z_{i+l}$. Hence
~~~math
 (3/2)^j|Z_{i+l}|
 \ \ge\ (|X_i|^{1/j}+|Y_l|^{1/j})^j
 \ \ge\ e^{jh(\theta)}|X_i|^\theta |Y_l|^{1-\theta}.
~~~
Put $u_i=|X_i|/|X|$, $w_l=|Y_l|/|Y|$. At a fixed $s$,
~~~math
 \sum_{i+l=s}u_i w_l
 \le\max_{i+l=s}(u_i^\theta w_l^{1-\theta})
       \sum_{i+l=s}u_i^{1-\theta}w_l^\theta
 \le\max_{i+l=s}(u_i^\theta w_l^{1-\theta})
~~~
by Hölder. Summing over $s$ proves (4). The cosets allow the selected steps to span a proper subgroup of arbitrary index. Only the combined support needs the independent binary summands.

## A projection losing little relative to its dimension

Let $\Lambda\subset\mathbb Z^n$ be the relation kernel for $1,x,\ldots,x^{n-1}$ modulo $p$. Use the minima
~~~math
 B_v=\min_{M\subseteq\Lambda}
           \big((n-\mathrm{rank}\,M)v+\ln\det M\big),\qquad
 k_v=n-\mathrm{rank}\,M_v ,
~~~
where $M_v$ is a greatest-rank minimizer and determinants are Euclidean covolumes. The function $B_v$ is the minimum of finitely many affine functions, one for each possible rank, with right derivative $k_v$. The least determinant at each rank exists by integrality of the squared determinants. Put $u=\ln\sqrt2$, $v_0=\tfrac12\ln(1/a)$. By the [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and [codimension bound (4)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support),
~~~math
     B_u\le48na,\qquad k_u\ll na/\ln(1/a),\qquad B_{v_0}\ll na.
~~~
Here the last bound follows by testing $M_u$ and $v_0>u$ for small $a$.

Choose the first $v\ge v_0$ with
~~~math
                        k_v\ge 10^5 n e^{-2v},\qquad k=k_v.          \tag{5}
~~~
Until this happens the increase of $B_v$ is at most
$`\int_{v_0}^\infty 10^5 n e^{-2t}\,dt=5\cdot10^4 na`$.
The crossing must occur since $B_\infty=\ln p$ by the full kernel and $a$ is sufficiently small. There is a first such point by the finite affine description and the right derivative convention. Thus
~~~math
     0\lt k\le k_u,\qquad kv\le B_v\ll na,\qquad 2B_v<\ln p.
~~~

The minimizer is primitive in $\Lambda$ by minimality, so its index in its integer saturation divides $p$. Its determinant is below $p$, forcing saturation. Project orthogonally by $\pi$ off its span, and put $z_i=\pi e_i$ for the standard coordinate vectors. For $`I\subseteq\{0,\ldots,n-1\}`$ write $Z(I)$ for the binary support of the $z_i$ on $I$ and $S(I)$ for the corresponding modular support. Projection equality implies modular equality, so $|Z(I)|\ge|S(I)|$.

In the other direction every modular fiber has at most $\exp(k/100)$ projections. Indeed subtracting one representative, all projected differences lie in $\pi\Lambda$ in the ball of radius $\sqrt n$. Every positive-rank sublattice of $L=e^{-v}\pi\Lambda$ has determinant at least one by lifting through $M_v$ and testing the minimum. Apply the [weakly stable Gaussian bound (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) to this rank-$`k`$ lattice with $t=1/20$. It gives
~~~math
 \begin{aligned}
 \ln\#\{y\in L:\|y\|\le\sqrt n e^{-v}\}
 &\le 200ne^{-2v}-k\ln(1-e^{-400/(4\pi\mathrm e)})
 \\ &\le k/100
 \end{aligned}
~~~
by (5), where $\pi$ in the numerical constant denotes the circle constant. In particular
~~~math
                \ln|Z(\{0,\ldots,n-1\})|\le\ln Y_1+k/100.             \tag{6}
~~~
This error will be paid only on the full support.

## The rank on every progression

At threshold $v$ the minima for consecutive widths from $n$ to $n+k$ are at most $B_v+kv\le2B_v<\ln p$ by padding. The same saturation argument applies there. By the [two padding inclusions and the consecutive shifts lemma](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), codimensions are nonincreasing, positive, and at two consecutive equal codimensions the smaller minimizing span consists of the multiples of a primitive polynomial $G$ of that codimension as degree. Indeed both paddings of each nonzero minimizing lattice are contained in the next, and together they increase the rank by at least one. Such an equal pair occurs since the initial codimension is $k$ and the final one is positive. Saturation puts $G$ in the modular kernel and the inclusions make every row of $M_v$ divisible by $G$.

Choose an irreducible factor $P$ of $G$ vanishing at $x$ and set $H=\ln M(P)$. Then $\deg P\le k$ and $(n-k)H\le\ln\det M_v\le B_v$. Indeed in an integer row basis with increasing leading positions each orthogonalized row is still divisible by $P$ over the reals, and its quotient has nonzero integral leading coefficient by Gauss's lemma before orthogonalization. Jensen and Parseval give norm at least $e^H$. Thus $H\ll a$, making both end coefficients units. The factor is noncyclotomic by the [complex cycle bound (2)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), since its order would be at least $n$ and the relation determinant would have log at least $(n-k)(\ln2)/3$. Take any root $\alpha$ of $P$.

In particular a rational dependence of projected steps implies the same dependence on the powers of $\alpha$. On a progression of length $m$ and step $q$, the projected steps therefore have rank at least $\min(m,d/e_q)$ by the minimal polynomial of $\alpha^q$.

## The interleaved supports

Split the $n$ positions into their $q$ residue classes $I_j$ modulo $q$ with lengths $m_j$, for $0\le j<q$. The lengths sum to $n$. Cutting the word at $x^q$ into consecutive blocks of these lengths gives
~~~math
                   \ln Y_q\le\sum_{j=0}^{q-1}\ln|S(I_j)|
                             \le\sum_{j=0}^{q-1}\ln|Z(I_j)|.         \tag{7}
~~~
Recursively divide the list of classes into two lists of sizes as equal as possible, stopping at singleton lists. At any internal node let $m$ be its number of classes, $\theta$ the fraction in the left child, and $j$ the rank of its projected steps. Its support is the sum of the two child supports. Selecting $j$ independent steps in the node gives the required binary summands for (4). Since $\theta\in[1/3,2/3]$,
~~~math
                      h(\theta)-\ln(3/2)\ge(\ln2)/3.
~~~
Iterating (4), the log support of the root exceeds the average of the leaf log supports by at least $(\ln2)/3$ times the sum of $mj/q$ over the internal nodes. At the root $j=k$. At every other internal node $j\ge l_q$ since it contains a whole class. The sum of $m/q$ over internal nodes equals the mean leaf depth and is at least $\log_2 q$ by Kraft's equality and Jensen. Equations (6)–(7) prove (1).

For (2), group the classes into consecutive batches of size $e_q$, with a possibly shorter final batch. The native supports at $\alpha$ in any one batch add directly, since the corresponding consecutive powers of $\alpha$ are independent over $\mathbb Q(\alpha^q)$. Their sizes dominate the modular sizes by reduction. The size of their sum is at most the full projected size since projection equality implies native equality. Thus each batch in the first sum of (7) costs at most $\ln Y_1+k/100$ by (6).

Finally a violation implies $q\le n$ and $a<(\ln2)/(q-1)$. For sufficiently large $q$ this gives $k\le n/q$ by the upper bound on $k$. Also $k/100=o(\ln Y_1)$ uniformly as $q\to\infty$ in this range. If $e_q\ge2$, (2) rules out a violation. Hence $l_q=d$ and (1) gives (3). The argument leaves open the case where $q(k+d\ln q)$ is small compared with $\ln Y_1$.
