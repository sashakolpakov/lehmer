# The largest fiber of two integer dilates in the prime cycle

## An identity between the largest and average fibers

At an $n$-bit prime $p$, let $x$ have order at least $n$. Use the ordinary binary readings and their doubling,

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
       S=\ln|A|,\qquad k=\log_2(|A+A|/|A|).
~~~

For proper $A$, let $L$ be the greatest number of steps in an arithmetic progression of nonzero step contained in $A$. For coprime positive integers $a\le q$ put

~~~math
 \begin{aligned}
   f(t)&=\#\{(u,v)\in A^2: au+qv=t\},
   \\ Y&=|\{t:f(t)>0\}|,\qquad M=\max_t f(t),
   \\ P&=\Pr\{a(U-U')\in q\cdot(A-A)\},
 \end{aligned}
~~~

where $U,U'$ are independent uniform elements of $A$ and the dot denotes scalar multiplication. Each input value counts once regardless of how many words give it. Equal entries of a pair are allowed.

**Theorem.** Suppose $n\to\infty$, $S=o(n)$ and $k\le n^{1-\delta}$ for fixed $`0<\delta<1`$. For a sufficiently large absolute constant $C$, uniformly for $1\le a\le q\le L/n^C$ with $\gcd(a,q)=1$,

~~~math
 \boxed{\begin{aligned}
         \ln\frac{YM}{|A|^2}
           &= k\ln(1+a/q)+o(k),
         \\ \ln\frac{Y P}{|A|}
           &= k\ln(1+a/q)+o(k).
 \end{aligned}}                                                       \tag{1}
~~~

The second estimate also holds with $P$ replaced by the largest conditional probability over all values of $U'$. The error scale is $o(k)$ even for exponentially growing coefficients. In particular, uniformly for $a=o(q)$, the additive energy satisfies

~~~math
               1\le \frac{Y\sum_t f(t)^2}{|A|^4}\le e^{o(k)}
~~~

by Cauchy–Schwarz and $`\sum_t f(t)^2\le M|A|^2`$. For adjacent coefficients $a=q-1$ the factor between the largest and average nonempty fiber sizes is $(2-1/q)^k e^{o(k)}$.

## The auxiliary lattice and the rounding estimates

We collect the inputs from [the lift and progression bounds](weighted-sums-of-arbitrarily-many-copies-from-two-ordinary-counts.md#the-lift-and-the-size-of-a-progression). There is an algebraic unit of degree $d\sim k$ and log measure $H\to0$ with $S\sim nH$ and

~~~math
                \ln L=nH/d+O(\ln n),\qquad \ln n=o(nH/d).
~~~

We identify the readings with the readings at this unit. The norm bound there preserves all equalities needed here since $2q\le\exp(n/(4k))$ eventually. This includes the incidences in $P$, which are equalities of two weighted pairs after reordering.

Use the [auxiliary multiple and rounding estimates (3)–(5)](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#choosing-the-interval-by-volume) at width $n$, with the parameter $`T=c_\delta\ln d`$ used in the lift. Write $D=d+s$ for the degree of the multiple, $s=o(d)$, and let $V$ be its power matrix. Set

~~~math
 \begin{aligned}
     B&=V\{0,1\}^n,\qquad \mu=V\mathbf1/2,\qquad
                         Z=V[-1/2,1/2]^n,\qquad v=\mathop{\mathrm{vol}}(Z),
     \\ \pi&:\mathbb R^D\longrightarrow\mathbb R^d,\qquad
                         K=\mathbb Z^D\cap\ker\pi,\qquad r=|K\cap 2Z|,
 \end{aligned}
~~~

where $\pi$ is reduction to the original power basis. Thus $B\subseteq\mu+Z$, $\pi B=A$ and $\ker\pi$ has dimension $s$. We use $`\|\cdot\|_Z`$ for the norm with unit ball $Z$. Choose

~~~math
           \epsilon=\max\{n^{-1/2},H^{1/4},\sqrt{s/d}\}.
~~~

Then $\epsilon=o(1)$ and $s\ln(1/\epsilon)=o(d)$. A measurable fundamental cell of $\mathbb Z^D$ lies in $\epsilon Z$ since the cited cell has radius $O(\sqrt H)$.

The rounding estimates give a symmetric convex body about $\mu$, denoted by $`C_0`$, with

~~~math
 \begin{aligned}
      C_0&\subseteq\mu+Z,\quad (C_0+10\epsilon Z)\cap\mathbb Z^D\subseteq B,
      \\ \mathop{\mathrm{vol}}(C_0)&\ge v e^{-o(d)},\qquad
                          |C_0\cap\mathbb Z^D|\ge v e^{-o(d)},
      \\ r|A|&=v e^{o(d)} .
 \end{aligned}                                                        \tag{2}
~~~

Indeed take $`\mathcal C_1(I;10\epsilon)`$ there. The margin follows since $10\epsilon Z=V[-5\epsilon,5\epsilon]^n$. The volume estimate follows by the same minor average as the lattice count, or by attaching cells to points of the body with twice the margin. For the last line use the kernel estimate there and the fact that each fiber of $\pi$ on $B$ has at most $r$ points by subtraction. In particular $`A_0=\pi(C_0\cap\mathbb Z^D)`$ has size at least $`|A|e^{-o(d)}`$.

We also need [the short directions (7)](weighted-sums-of-arbitrarily-many-copies-from-two-ordinary-counts.md#the-lower-bound-up-to-almost-the-full-height) with $R=2q$. The upper cutoff here ensures (5) there by increasing $C$. There is a lattice $\Lambda\subseteq\mathbb Z^D$ of rank $d$ with a basis in $(10ndq)^{-1}Z$. Let $W$ be its real span and $\rho$ the quotient map by $W$. Rounding in the scaled basis gives

~~~math
       W\subseteq q\Lambda+\epsilon Z,\qquad
       \dim(\mathbb R^D/W)=s.                                         \tag{3}
~~~

In particular if $\rho z\in c\rho Z$ then $z$ is within $c+\epsilon$ of $q\Lambda$ in the norm of $Z$. We use (3) also with rounding error $\epsilon/2$, since the basis gives error at most $1/(20n)$.

Here are two packing conventions. In either $s$-dimensional space, a bounded multiple of the unit ball ($Z\cap\ker\pi$ or $\rho Z$) can be partitioned into $e^{o(d)}$ sets of diameter at most $\epsilon/2$ in its norm. Indeed a maximal separated set gives a cover with at most $(1+O(1)/\epsilon)^s$ balls of radius $\epsilon/4$. The same estimate holds for any fixed positive multiple of $\epsilon$ in place of $\epsilon/2$. Also, uniformly for $1\le w\le 3$ and arbitrary translates,

~~~math
          |\pi((z+w Z)\cap\mathbb Z^D)|
                      \le w^D v e^{o(d)}/r.                          \tag{4}
~~~

Choose one lattice point per projected value and add all $r$ points of $K\cap2Z$. The sums are distinct and lie in $e^{o(d)}$ translates of $(w+\epsilon)Z$ by the packing in $\ker\pi$. Attaching the cell costs at most a further $\epsilon$ in radius. Likewise $`|K\cap4Z|\le r e^{o(d)}`$ by packing and subtraction.

## A separation argument for congruence classes

For $c>0$ define the symmetric set of integer vectors

~~~math
                 \mathcal D(c)=q\mathbb Z^D+(K\cap cqZ).
~~~

Take a maximal set $G\subseteq\epsilon Z\cap\mathbb Z^D$ such that

~~~math
        a(g-g')\notin \mathcal D(10)\qquad(g,g'\in G,\quad g\ne g').            \tag{5}
~~~

We will use the same $G$ for the support, largest fiber and incidences. Write $`m=|G|`$.

First, for each $u'\in A$ the set $\mathcal I(u')$ of $u\in A$ with $a(u-u')\in q\cdot(A-A)$ satisfies

~~~math
                       |\mathcal I(u')|\le |A| e^{o(d)}/m.                    \tag{6}
~~~

Take one representative in $B$ of each such $u$ and add $K\cap2Z$, giving a set $X$ of size $`r|\mathcal I(u')|`$. For any $`x_1,x_2\in X`$ we have $`a(x_1-x_2)\in \mathcal D(10)`$. Indeed subtract their two incidences with $u'$ and lift the resulting difference of differences to $b\in(B-B)-(B-B)\subseteq4Z$. Then $`a(x_1-x_2)-qb\in K`$ and it lies in $10qZ$ since $X\subseteq\mu+3Z$ and $a\le q$. Thus the translates $X+g$, $g\in G$, are disjoint. Their union lies in $\mu+(1+\epsilon)Z+(K\cap 2Z)$. Packing the kernel and attaching cells as in (4) bounds its size by $v e^{o(d)}$. This proves (6) by (2).

Second, $B$ can be partitioned into at most $m e^{o(d)}$ classes such that

~~~math
                   a(b-b')\in \mathcal D(\epsilon)
                      \quad\text{within each class}.                 \tag{7}
~~~

Partition $\rho B$ into $e^{o(d)}$ sets of diameter at most $\epsilon/2$. In each part fix a lift $`b_*`$ from $B$. By (3) every other $b$ in this part has

~~~math
        b-b_*=q\lambda+z,\qquad
                   \lambda\in\Lambda,\qquad z\in\epsilon Z\cap\mathbb Z^D.
~~~

The same holds for $`b_*`$ itself. Maximality in (5) gives a $g\in G$ with $a(z-g)=qh+\kappa$ for $h\in\mathbb Z^D$ and $\kappa\in K\cap10qZ$. Group by $g$ and partition the vectors $\kappa/q$ in $\ker\pi$ into $e^{o(d)}$ parts of diameter at most $\epsilon$. Subtraction proves (7), with the asserted number of classes.

## Counting fibers and the support

Put $c=a/q$. Take one lift in $`C_0\cap\mathbb Z^D`$ per member of $`A_0`$ and partition these lifts as in (7). In each nonempty class fix $`b_0`$ and for every $b$ there write

~~~math
             a(b-b_0)=q z_b+\kappa_b,\qquad
          z_b\in\mathbb Z^D,\quad \kappa_b\in K\cap\epsilon qZ .
~~~

Round $`\mu+c(b_0-\mu)`$ to $h\in\mathbb Z^D$ with error in $\epsilon Z$. Then $`h-z_b`$ lies within $2\epsilon$ of $\mu-c(b-\mu)$ in the norm of $Z$. This last point belongs to $`C_0`$ by symmetry and convexity, so $`h-z_b\in B`$ by (2). All the pairs $`(\pi b,\pi(h-z_b))`$ in this class give the same weighted sum $`a\pi b_0+q\pi h`$. The largest class gives $`M\ge |A| e^{-o(d)}/m`$. Every pair of first coordinates within a class gives an incidence in $P$, so summing squared class sizes and applying Cauchy–Schwarz gives $P\ge e^{-o(d)}/m$. For the reverse bounds use (6), since the first coordinates in a single fiber are distinct and incident with each other. We have proved

~~~math
     \frac{M}{|A|}=\frac{e^{o(d)}}{m},\qquad
        P=\frac{e^{o(d)}}{m},\qquad
        \max_{u'}\frac{|\mathcal I(u')|}{|A|}=\frac{e^{o(d)}}{m}.             \tag{8}
~~~

For the upper bound on $Y$ use (7) on all of $B$ and the same decomposition at $`b_0`$ in each class. For $b$ in this class and arbitrary $b'\in B$,

~~~math
               a\pi b+q\pi b'=a\pi b_0+q\pi(b'+z_b).
~~~

All $`b'+z_b`$ are integer points in a single translate of $(1+c+\epsilon)Z$ since $`z_b=c(b-b_0)-\kappa_b/q`$. By (4) and (2),

~~~math
                        Y\le m(1+c)^D|A| e^{o(d)} .                   \tag{9}
~~~

For the lower bound partition $`\rho C_0`$ into $e^{o(d)}$ measurable sets of diameter at most $\epsilon$. Some inverse image $`C_*\subseteq C_0`$ of one part has volume at least $v e^{-o(d)}$. Fix a point of $`C_*`$ and round it to an integer vector $t$ with error in $\epsilon Z$.

For each $g\in G$ and each $`u\in C_*`$, we have $\rho(u-t-g)\in3\epsilon\rho Z$. Thus (3) gives $`b_1\in t+g+q\Lambda`$ within $4\epsilon$ of $u$. Round $`u+c(u-b_1)`$ to $`b_2\in\mathbb Z^D`$ by subtracting an element of the fixed fundamental cell. Both $`b_1,b_2`$ are in $B$ by (2), since each is within $5\epsilon$ of $u$.

For fixed $g$, the translates of the cell by $`c b_1+b_2`$ therefore cover $`(1+c)C_*`$. Since the cell has volume one, we obtain at least $(1+c)^D v e^{-o(d)}$ distinct integer outputs $`a b_1+q b_2`$ before projection. Within this family differences of outputs lie in $q\mathbb Z^D\cap 4qZ$. In any one fiber of $\pi$, subtract one of the outputs and divide by $q$. This gives distinct points in $K\cap4Z$, so the fiber size is at most $r e^{o(d)}$.

Different $g$ give disjoint projected families. Indeed equality would place the unprojected difference in $K\cap4qZ$, and it is congruent to $a(g-g')$ modulo $q\mathbb Z^D$, contrary to (5). Summing over $G$ gives the reverse of (9) up to $e^{o(d)}$. Combining with (8) and $D\sim d\sim k$ proves (1).

## When the largest adjacent fiber first falls below a fixed threshold

For any proper $A$ define $`Q_*`$ to be the first integer $q\ge2$ for which the largest fiber with coefficients $(q-1,q)$ has size less than $2^{k/2}$. Use $+\infty$ if there is no such integer. Under the hypotheses of (1),

~~~math
                      \ln Q_*=\ln L+O(\ln n).                         \tag{10}
~~~

Indeed $`Y\le |A|^2`$ and $1+(q-1)/q\ge3/2>\sqrt2$. Hence (1) gives the required lower bound even if the support is nearly of size $`|A|^2`$. For the other direction, the [coprime pair bound](a-single-missing-value-for-any-primitive-list-of-weights.md#a-large-individual-coefficient) gives injectivity at $q=\lfloor n\exp(nH/d)\rfloor+1$, which is in the range of the norm comparison. This proves (10).

In particular uniform exponential growth of the original binary sets is equivalent to the existence of $c>0$ such that at arbitrarily large $n$, **every** proper input with $\sqrt n/2\le k\le2\sqrt n$ satisfies $`Q_*>2^{cn/k}`$. To see necessity, under growth we have $S\ge\eta n$ for a fixed $\eta>0$. For $2\le q\le 2^{cn/k}$ put $`j=\lceil\log_2(2q)\rceil`$. The support lies in $(2^j-1)A$ with repeated addition. The [binary dilation estimate (5)](a-single-missing-value-for-any-primitive-list-of-weights.md#why-one-deficit-suffices) gives $\ln M\ge S-4jk\ln 2\ge\eta n/2$ for sufficiently small $c$ and large $n$. Conversely, failure of growth gives [inputs at every large bit length](a-single-missing-value-for-any-primitive-list-of-weights.md#why-one-deficit-suffices) with $S=o(n)$ and $k\sim\sqrt n$. There $\ln L\sim S/k$ and (10) implies $`\ln Q_*=o(n/k)`$. Proving a positive lower bound for $`k\ln Q_*/n`$ on the indicated inputs remains open.
