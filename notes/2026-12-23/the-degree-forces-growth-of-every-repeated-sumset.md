# The degree forces growth of every repeated sumset

In the [small doubling path and orbit tests](low-degree-from-many-affine-paths-in-a-set-of-small-doubling.md) one can improve the degree bound to

~~~math
                \boxed{d\le \log_2 K+O((\ln m)^{19}/m).}              \tag{1}
~~~

The additive estimate behind (1) is sharp for the lattice boxes in the [orbit construction](one-orbit-intersection-versus-one-repeated-sumset.md#a-box-that-works-at-every-sufficiently-large-width). For a fixed unit of degree $d$ their doubling is at most $(1+o(1))2^d$ by counting in the doubled region. The version at the end applies to those boxes without a small cost hypothesis. The proof below also gives simultaneous growth at much larger multiplicities.

## Statement

Put $L=\ln m$, $`n=m\lceil\log_2(2m)\rceil^4`$. Let $p$ be an $n$-bit prime, let $x$ have order greater than $\sqrt p$ in $`\mathbb F_p^\times`$, and let $C=-C$ contain zero. Write

~~~math
  2^{m-1}\le k=|C|\le2^m,\qquad K=|C+C|/k,\qquad
  r=\max(1,\ln(3K)\ln\ln(3K)).
~~~

For either cost $E$ of the [low degree theorem (1)](low-degree-from-many-affine-paths-in-a-set-of-small-doubling.md#estimates-for-both-tests) suppose $E=o(m)$ and $r\le L^{4-\epsilon}$ for a fixed $0\lt\epsilon\le3$. Take the polynomial $F$ given there and put $d=\deg F$. For every integer $t$ in the indicated range we have

~~~math
  \boxed{\displaystyle
    \frac{|tC|}{k}\ge
        \left(1-O\left(\frac{L^{18}\ln(tm)}m\right)\right)t^d,
          \qquad 2\le t\le \exp(m/L^{19}).}                            \tag{2}
~~~

Here $tC$ denotes a sum of $t$ copies. The error tends to zero uniformly, and $t=2$ gives (1). In particular a test at growing $K$ only needs degrees up to $`\log_2 K+o(1)`$. A positive rate independent of that cutoff remains open.

We first show how the long sides of a progression covering $C$ force growth of repeated sums. We then use the polynomial to show that at least $d$ sides must be long.

## A box valid at many scales

In this part and through (8) we only use $p>e^{2m}$, the size bounds for $C$ and $r\le L^4$. We do not require any surviving paths or symmetry. Set

~~~math
          D=\left\lceil\exp(2m/L^{14})\right\rceil,
                    \qquad B=\exp(m/L^9).
~~~

We obtain a symmetric generalized arithmetic progression

~~~math
    Q_v=\left\{\sum_{i=1}^b u_i g_i:\ u_i\in\mathbb Z,\quad
                            |u_i|\le vN_i\right\}
                   \qquad (1\le v\le D,\ v\in\mathbb Z)
~~~

with $`N_i`$ positive integers, injective coordinates even at $v=D$, and

~~~math
     b=O(L^4),\qquad |Q_D|\le k\exp(O(m/L^{10})),\qquad
     C\subseteq X+Q_1,\quad |X|\le\exp(O(L^4)).                       \tag{3}
~~~

Here are the costs of the structural results. [Raghavan, Theorem 1.4](https://arxiv.org/pdf/2512.11217v2#page=2) gives the stated number of translates of a convex coset progression of dimension $a=O(L^4)$ and size at most $k\exp(O(L^4))$. The subgroup is trivial by size. Write the progression as $\phi(V\cap\mathbb Z^a)$ for a symmetric convex body $V$ and an additive map $\phi$. By [Tao and Vu, Theorem 1.6, inclusions (1) and (2)](https://arxiv.org/pdf/math/0701005#page=3), the lattice points of $V$ are contained in a symmetric progression of rank at most $a$ inside $cV$, with $\ln c=O(a\ln(2a))$. Its image under $\phi$ has size at most $(2c+1)^a$ times that of the original image. Indeed a maximal family in $cV\cap\mathbb Z^a$ with differences of distinct members outside $V$ has that cardinality bound by packing translates of $V/2$, and the translates of $V\cap\mathbb Z^a$ at its members cover the lattice points of $cV$.

Apply [Tao and Vu, Corollary 1.18](https://arxiv.org/pdf/math/0701005#page=7) to this image with properness parameter $D$. It is contained in a $D$-proper coset progression of rank at most $a$ with size increased by at most $D^a\exp(O(a^2\ln(2a)))$. Their size convention is image cardinality even before properization. The subgroup is again trivial by size. Round the lengths down and discard zero lengths. Passing to scale $D$ costs at most another $D^a$, which gives (3). The initial rank is positive since the covering number is smaller than $k$.

Call index $i$ long if $`N_i\ge B`$ and write $s$ for the number of long indices. In particular $s\ge1$ for large $m$. Otherwise $`k\le |X|(2B+1)^b=\exp(o(m))`$. By fixing all the other coordinates in (3) we have a cover of $C$ by at most

~~~math
           |X|(2B+1)^b\le \exp(O(m/L^5))                              \tag{4}
~~~

translates of the progression on the $s$ long indices alone.

## A local sum in the box

Let $`Y_1,\ldots,Y_t`$ be nonempty sets each contained in a translate of $`Q_v`$, where $tv\le D$. Then

~~~math
  |Y_1+\cdots+Y_t|\ge
      t^s\prod_{j=1}^t |Y_j|^{1/t}
                -\frac{s t^b |Q_v|}{B}.                              \tag{5}
~~~

Remove the translates and work in integer coordinates. We can count distinct sums there by injectivity. For each $j$ write $`f_j(y)`$ for the fiber size at the remaining $b-s$ coordinates $y$. First fix a tuple of nonempty fibers. Their sum on the long coordinates has cardinality at least

~~~math
      t^s\prod_{j=1}^t f_j(y_j)^{1/t}
          -\frac{s t^s}{B}\prod_{i\ \mathrm{long}}(2vN_i+1).          \tag{6}
~~~

To see this, compress all $t$ fibers along the same long coordinate, replacing every line section of size $h$ by $`\{0,\ldots,h-1\}`$. This cannot increase the sumset size. For a fixed projected sum, compressed nonempty sections give nested initial intervals, and the original sum on that line has size at least the largest such length by the integer sumset inequality. Repeat along every long coordinate. Downward closure along the earlier coordinates persists since the line sections are nested along those coordinates.

The resulting sum $S$ is a down-set. Adding a unit cube to each compressed fiber and applying the continuous Brunn–Minkowski inequality and arithmetic-geometric mean gives

~~~math
      \mathop{\mathrm{vol}}(S+[0,t]^s)\ge
             \left(\sum_j f_j(y_j)^{1/s}\right)^s
                       \ge t^s\prod_j f_j(y_j)^{1/t}.
~~~

The volume on the left counts $`S+\{0,\ldots,t-1\}^s`$. Expanding one coordinate at a time adds at most $t-1$ points on each occupied line, with at most $`\prod_{h\ \mathrm{long},\ h\ne i} t(2vN_h+1)`$ lines at coordinate $i$. Summing and using $`N_i\ge B`$ gives (6).

For each sum of the remaining coordinates use the tuple attaining the largest product in (6). To sum these products, put $`M_j=\max f_j`$ and $`u_j=f_j/M_j`$. Then

~~~math
  \sum_z\max_{y_1+\cdots+y_t=z}\prod_j u_j(y_j)^{1/t}
                \ \ge\ \max_j\sum_y u_j(y)
                \ \ge\ \prod_j\left(\sum_y u_j(y)\right)^{1/t}.
~~~

For the first inequality fix all but the $`j`$th coordinate at maximizers and use $`u_j^{1/t}\ge u_j`$. Restoring $`M_j`$ gives the main term of (5). There are at most $`\prod_{i\ \mathrm{not\ long}}t(2vN_i+1)`$ possible fiber sums, so the error in (6) gives the error in (5).

## Passing from one box to the whole set

Fix $t$ in (2), put $W=tm^2$ and $J=\lfloor m/(L^{14}\ln W)\rfloor$. Define

~~~math
                 a(v)=\max_h |C\cap(h+Q_v)|.
~~~

Since $`a(1)\ge k/|X|`$ and $a(W^J)\le k$, there are consecutive powers $w,v=Ww$ in this list from $1$ through $W^J$ such that

~~~math
          1\le a(v)/a(w)\le \exp(O(L^4/J))
                    =1+O(L^{18}\ln(tm)/m).                            \tag{7}
~~~

In particular $J$ tends to infinity uniformly and $tv\le D$. Take $A$ to be a maximizing intersection at $w$ and $`Y_h=C\cap(h+Q_v)`$. Apply (5) with $t-1$ copies of $A$ and one $`Y_h`$ for every nonempty intersection. The main term is at least $`t^s |Y_h| a(w)/a(v)`$ by $`|Y_h|\le a(v)`$. Also $`\sum_h |Y_h|=k|Q_v|`$. On the other side, each point of $tC$ can be counted for at most $`|Q_{v+(t-1)w}|`$ different $h$, by the location of the boxes. The number of $h$ with $`Y_h`$ nonempty is at most $`|X||Q_{v+1}|`$ by (3). Thus

~~~math
 |tC|\,|Q_{v+(t-1)w}|\ge
       t^s\frac{a(w)}{a(v)}k|Q_v|
          -|X||Q_{v+1}|\frac{s t^b |Q_v|}{B}.
~~~

The error divided by $`k|Q_v|`$ is at most $\exp(-m/(2L^9))$ by (3), $b\ln t=O(m/L^{15})$ and the choice of $B$. Finally

~~~math
       |Q_{v+(t-1)w}|/|Q_v|\le(1+(t-1)/W)^b=1+O(L^4/m^2).
~~~

Together with (7) this proves the purely additive estimate

~~~math
           |tC|/k\ge (1-O(L^{18}\ln(tm)/m))\,t^s.                     \tag{8}
~~~

The same $s$ and cover (4) work for every $t$, even though the two scales in (7) may change.

## How the degree bounds the number of long axes

Return to the hypotheses of (2). We know $d=O(L^{4-\epsilon})$, $F(x)=0\bmod p$, and $H=\ln M(F)=o(1)$. With $U=\lceil e^m\rceil$ all the $(U+1)^d$ sums

~~~math
                       \sum_{i=0}^{d-1} c_i x^i,
                         \qquad 0\le c_i\le U,\quad c_i\in\mathbb Z
~~~

are distinct. Otherwise a nonzero difference polynomial $g$ of degree below $d$ has nonzero resultant with $F$, divisible by $p$. But

~~~math
           |\mathop{\mathrm{Res}}(F,g)|\le(dU)^d e^{dH}
                                       =e^{o(n)}\lt p
~~~

by the product over the roots of $F$.

As in the [common translate argument](low-degree-from-many-affine-paths-in-a-set-of-small-doubling.md#a-common-sequence-of-translates), some fixed affine instruction word keeps $\exp(\Omega(m))$ starts in $C$ for all $m$ steps. For the orbit cost use the zero word. Label the states by the cover (4). Through the first $d$ states including the start there are only $\exp(O(dm/L^5))=\exp(o(m))$ label sequences. Two distinct starts have identical labels. Their nonzero difference $z$ satisfies

~~~math
          z x^i\in
              \left\{\sum_{h\ \mathrm{long}} u_h g_h:
                    u_h\in\mathbb Z,\ |u_h|\le 2N_h\right\}
                       \qquad (0\le i\lt d).
~~~

Multiplying the distinct sums by $z$ and counting the enlarged integer box gives

~~~math
          (U+1)^d \le
             \prod_{h\ \mathrm{long}}(4dU N_h+1)
                  \le (2dU)^s |Q_1|.
~~~

If $d\ge s+1$, taking logs implies $m\le m\ln2+o(m)$ by (3), a contradiction. Hence $s\ge d$. Substitution in (8) proves (2).

The last argument also applies whenever $r\le L^4$, a monic irreducible integer polynomial $F$ vanishes at $x$ modulo $p$ with $d=o(L^4)$ and $H=O(1)$, and one instruction word keeps $\exp(\Omega(m))$ starts inside $C$ through the first $d$ states. These assumptions suffice for the resultant and label counts. For the fixed-unit boxes cited above, choose the normalization giving $`|C|\sim(3/4)2^m`$. The zero word works for $`\gg_F \exp(m(\ln 2-H))`$ starts, with $H\lt\ln 2$. Thus the lower bound matches their doubling up to a factor tending to one.
