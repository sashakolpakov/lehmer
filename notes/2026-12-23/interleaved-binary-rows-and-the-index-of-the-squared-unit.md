# Interleaved binary rows and the index of the squared unit

## A bound at the original width

In any commutative ring put

~~~math
    A_m(z)=\left\{\sum_{i=0}^{m-1} b_i z^i:b_i\in\{0,1\}\right\},
    \qquad S_m(z)=\ln|A_m(z)|,\qquad A_0(z)=\{0\}.
~~~

Let $n$ be sufficiently large, $p>2^{n-1}$ prime and $x$ of order at least $n$ in $`\mathbb F_p^\times`$. Suppose $`s=S_n(x)/n`$ is sufficiently small. All constants are absolute.

**Theorem.** There is one nontorsion algebraic unit $\alpha$ with a homomorphism $`\mathbb Z[\alpha]\to\mathbb F_p`$ sending $\alpha$ to $x$. Write

~~~math
 \begin{aligned}
    z_j&=\alpha^{2^j}, & L_j&=\mathbb Z[z_j],
       & I_j&=\{b\in L_{j+1}:z_j b\in L_{j+1}\},
    \\ N_j&=\lceil n/2^j\rceil, & m_j&=N_j-N_{j+1},
       & D_j&=\ln |A_{m_j}(z_{j+1})\bmod I_j|.
 \end{aligned}
~~~

Reduction modulo the zero ideal means retaining the algebraic value. For every integer $h\ge0$,

~~~math
 \boxed{\displaystyle
   S_n(x)+E\ \ge\ S_{N_h}(z_h)+\sum_{j=0}^{h-1}D_j
        \ \ge\ S_{N_h}(x^{2^h})+\sum_{j=0}^{h-1}D_j .}                \tag{1}
~~~

The [single error](#one-lattice-and-one-error) satisfies $0\le E\ll n\exp(-c\ln(1/s)/s)$. It is independent of the number of rows and applies also to the [arbitrary splits](#arbitrary-strides-and-inherited-ideals) below. The terminal row and every odd row together use exactly the original $n$ positions.

* If the field degree drops on squaring $`z_j`$, then $`I_j=0`$, so $`D_j\ge S_{m_j}(x^{2^{j+1}})`$.
* Otherwise $`I_j`$ has index $`Q_j=[L_j:L_{j+1}]`$. Whenever the odd row covers this quotient, its contribution is exactly $`\ln Q_j`$.

In particular, if the degrees drop at all $h$ steps, then

~~~math
     S_n(x)+E\ge \sum_{r=0}^{2^h-1}
       S_{\#\{0\le i\lt n:i\equiv r\bmod 2^h\}}(x^{2^h})
       \ge S_n(x).                                                     \tag{2}
~~~

Here one splits *every* row at each step. We use the degree hypothesis for the upper estimate on the sum in (2). Bounding the individual quotient counts from below when degrees stay constant is a separate problem.

## One lattice and one error

Use the [construction at the original prime](the-original-prime-size-and-the-same-minimizing-partitions.md#one-algebraic-reading-at-a-given-multiplier). We recall the choices to specify which lift is used. Write

~~~math
  \Lambda_x=\{b\in\mathbb Z^n:\textstyle\sum_i b_i x^i=0\bmod p\},
  \qquad B_a=\min_{V\subseteq\Lambda_x}
         \{\ln\det V+a(n-\mathrm{rank}\,V)\},
~~~

where determinants are Euclidean covolumes in the spans. Let $M$ be the greatest-rank minimizer at $u=\ln\sqrt2$ and $`k=n-\mathrm{rank}\,M`$. Take the price $`a=a_*`$ of the [weighted determinant construction](the-original-prime-size-and-the-same-minimizing-partitions.md#choosing-the-polynomial-before-counting-fibers), specified by $`C_a(n)=\ln p-(1+(\ln p)/n)k`$. Let $R$ be its weighted optimizer and $U$ the greatest-rank optimizer for $`B_a`$. The linked argument proves

~~~math
    a\ge u+c_1 n/k,\qquad M\subseteq U\subseteq R\subseteq\Lambda_x,
    \qquad \ln\det U<\ln p .
~~~

Choose **any** monic irreducible factor $P$ of the primitive gcd of the rows of $R$ with $P(x)=0\bmod p$. The construction gives such a factor, and it is the minimal polynomial of a nontorsion unit. Fix a root $\alpha$ of this $P$. Every member of $U$ vanishes at $\alpha$. Evaluation modulo $p$ at $x$ factors through $\mathbb Z[\alpha]$, so every power $\alpha^t$ maps to $x^t$ simultaneously. We make no separate choice of a factor at a powered residue. In particular, we do not need uniqueness of a marked factor or optimality of the powered unit at its own width.

The same construction gives $1\le k\ll ns$ and $`s\le S_n(\alpha)/n\le96s`$, with $M$ also the greatest-rank optimizer at $\alpha$ at price $u$. Thus the [codimension bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $k\ln(1/s)\ll ns$.

Set $`r=n-\mathrm{rank}\,U`$, so $1\le r\le k$, and put

~~~math
    b=2\pi e\,n e^{-2a},\qquad
    E=b\ln(1+r/b)+r\ln(1+b/r).                                       \tag{3}
~~~

One can set $E=0$ if $`\sqrt n e^{-a}<1`$. Each $x$-value on the binary cube has at most $\exp(E)$ distinct cosets modulo $U$ above it. In particular for *any* set of binary words $W$,

~~~math
   \big|W\bmod U\big|\le e^E\left|\left\{\sum_i w_i x^i:w\in W\right\}\right|.   \tag{4}
~~~

Indeed $U$ is saturated in $\mathbb Z^n$. It is saturated inside $`\Lambda_x`$ by optimality, and a further saturation index would be $p$, exceeding its determinant. With $\pi$ orthogonal projection off its span, the lattice $`e^{-a}\pi\Lambda_x`$ is weakly stable by comparing with the trial obtained by adjoining lifts of any independent projected vectors to $U$. Subtract one word in a fixed fiber, project, and scale by $e^{-a}$. The resulting points for distinct $U$-cosets are distinct and lie in the ball of radius $\sqrt n e^{-a}$. A nonzero vector has length at least one. For any $w>0$, the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at scale $(4\pi e w)^{-1/2}$ bounds the log count by

~~~math
                       bw-r\ln(1-e^{-w}).
~~~

Taking $w=\ln(1+r/b)$ gives (3). Since $r\le n$, the bound is $O(n(1+a)e^{-2a})\ll n\exp(-c n/k)$, proving the assertion on the error.

## Ordered rows of an arbitrary partition

Take disjoint blocks $`B_0,\ldots,B_{q-1}`$ partitioning the positions, in any order. Identify coordinate subgroups with their zero extensions. For an additive subgroup $V\subseteq\mathbb Z^n$ write

~~~math
   W_i(V)=\mathop{\mathrm{proj}}_{B_i}
     \left(V\cap\mathbb Z^{B_0\cup\cdots\cup B_i}\right).
~~~

For any nonempty finite sets of row words $`C_i\subseteq\mathbb Z^{B_i}`$,

~~~math
       \left|\left(\prod_i C_i\right)\bmod V\right|
                      \ge \prod_i |C_i\bmod W_i(V)| .                 \tag{5}
~~~

Choose one word representing each coset attained in each row. If two distinct tuples have difference in $V$, at the **last differing row** $i$ the difference belongs to $`W_i(V)`$, contradicting the choice. This proof retains finite torsion in the row quotients. It works recursively on any row, with its new subgroup in place of $V$.

For binary rows and $V\supseteq U$, (4) and (5) bound the sum of the log counts at all leaves by $`S_n(x)+E`$. Equivalently, one may map $\mathbb Z^n$ into any abelian group by a homomorphism killing $U$ and count the values from each row modulo the subgroup generated by all earlier columns. This is (5) with $V$ the kernel. The estimates apply to every ordering and every splitting tree with the same $U$ and $E$.

## Arbitrary strides and inherited ideals

Start at $(m,z,J)=(n,\alpha,0)$. At a node with $J$ an ideal of $O=\mathbb Z[z]$, the count is $`|A_m(z)\bmod J|`$. Choose any stride $q\ge2$, let $y=z^q$, $L=\mathbb Z[y]$, and put

~~~math
  m_i=\#\{0\le l\lt m:l\equiv i\bmod q\},\qquad
  J_i=\{b\in L:z^i b\in J+\textstyle\sum_{a\lt i,\ a\ge0} z^a L\}
                   \qquad(0\le i\lt q).
~~~

Each $`J_i`$ is an ideal of $L$ since the defining sum is an $L$-module. The earlier columns of the finite word generate a subgroup contained in that sum modulo $J$. Enlarging the subgroup can only decrease the count. Thus (5) gives

~~~math
               |A_m(z)\bmod J|\ge \prod_{i=0}^{q-1}|A_{m_i}(y)\bmod J_i| .     \tag{6}
~~~

One may now choose the next stride independently at each child. If $J$ has finite index, the indices satisfy

~~~math
                          [O:J]=\prod_i[L:J_i].
~~~

Indeed the successive quotients on adjoining $z^i L$ to $J$ are $`L/J_i`$ and the final module is $O$. If $J=0$, exactly the first $[\mathbb Q(z):\mathbb Q(y)]$ child ideals are zero. This follows from linear independence of the initial powers of $z$ over $\mathbb Q(y)$ and clearing denominators in the dependence of each later power on the earlier ones.

Taking $q=2$ always and continuing down child zero leaves the ideal at that child equal to zero. Child one has length $`m_j`$ and ideal $`I_j`$ in the notation of (1). This proves (1) by (4) and (6). When the degree drops at every step, both children have zero ideal at every node. Splitting to depth $h$ gives the first inequality of (2) by reduction at $x$. The second follows by assembling all the modular rows, multiplying the row with label $r$ by $x^r$.

## Transfer at equal word lengths

For any $q\ge2$ use the first split in (6), so $m=n$, $z=\alpha$ and $J=0$. Write $`e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$. Then

~~~math
  \boxed{\displaystyle
    S_n(x)+E\ge \frac{e_q}{q} S_n(x^q)
       +\sum_{i=e_q}^{q-1}\ln|A_{m_i}(\alpha^q)\bmod J_i| .}           \tag{7}
~~~

Indeed the first $`e_q`$ rows give at least $`\sum_{i<e_q}S_{m_i}(x^q)`$. The lengths are nonincreasing, so this is at least $`e_q/q`$ times the sum over all $q$ rows. Concatenating consecutive blocks of these lengths at $x^q$ bounds $`S_n(x^q)`$ by that full sum.

There is also a comparison entirely in terms of common modular roots of the rows of $U$. Let $Z$ be any finite set of such roots in $`\overline{\mathbb F}_p^\times`$ containing $x$, and put

~~~math
   h_q=\#\{u\in Z:u^q=x^q\}.
~~~

Then

~~~math
           S_n(x)+E\ge \sum_{i\lt h_q}S_{m_i}(x^q)
                         \ge \frac{h_q}{q} S_n(x^q).                  \tag{8}
~~~

More generally let $`C_m(Z)`$ count the joint evaluations at all $u\in Z$ of a single binary word of length $m$, with $`C_m(\varnothing)=1`$. For a split into $q$ rows define

~~~math
  Z_i=\{y:\#\{u\in Z:u^q=y\}\ge i+1\}
                    \qquad(0\le i\lt q).
~~~

Then $`\sum_i|Z_i|=|Z|`$ by counting preimages and

~~~math
                   C_m(Z)\ge\prod_i C_{m_i}(Z_i).
~~~

Choose one representative per joint value in each child. At the last differing row $i$ of two representatives of the parent word, fix any $`y\in Z_i`$. If the parent evaluations coincide, the polynomial in $T$ whose coefficient of $T^a$ is the difference of the two row-$`a`$ evaluations at $y$ vanishes at all $u\in Z$ with $u^q=y$. Its degree is at most $i$ and it has at least $i+1$ distinct roots. Thus the row-$`i`$ evaluations agree throughout $`Z_i`$, contradicting the choice of representatives. This proves the product bound, which can again be iterated at separate strides in the children. At the root $`\ln C_n(Z)\le S_n(x)+E`$ by (4), and $`x^q\in Z_i`$ for $`i<h_q`$, proving (8).

In particular, a stride with $`S_n(x^q)\ge\delta n`$ and $`\max(e_q,h_q)\ge\delta q`$ for a fixed $\delta>0$ forces $`S_n(x)\gg_\delta n`$. For sufficiently small $s$ the error is at most $\delta^2 n/2$, and larger $s$ already gives this conclusion. The existence of such a stride is not established here.

## The finite quotient for one squaring

Let $`P_j`$ be the minimal polynomial of $`z_j`$ and write

~~~math
                P_j(T)=F_j(T^2)+T G_j(T^2).
~~~

In all cases the map $`Y\mapsto z_{j+1}`$ gives

~~~math
             L_{j+1}/I_j\simeq\mathbb Z[Y]/(F_j(Y),G_j(Y)).             \tag{9}
~~~

Indeed $`f(z_{j+1})\in I_j`$ exactly when $T f(T^2)-g(T^2)$ is an integral polynomial multiple of $`P_j`$ for some $g$. Writing the multiplier as $a(T^2)+T b(T^2)$, the odd part gives $`f=aG_j+bF_j`$. Conversely any such representation supplies $g$ by negating the even part. This is the two-row case of the [omitted class calculation](../2026-12-22/consecutive-residue-classes-and-the-index-at-each-divisor.md#a-direct-calculation-for-one-omitted-class).

Multiplication by $`z_j`$ induces an additive isomorphism from (9) to $`L_j/L_{j+1}`$ since $`L_j=L_{j+1}+z_j L_{j+1}`$. When the degrees agree, the two orders have full rank in the same field. The index is then finite and

~~~math
       Q_j^2=\frac{|\mathop{\mathrm{disc}}P_{j+1}|}{|\mathop{\mathrm{disc}}P_j|}.
~~~

This follows by changing the integral power basis in the determinant of the trace pairing. Thus over any consecutive steps $`a\le j<b`$ with unchanged degree and full coverage in each quotient, the sum of the corresponding $`D_j`$ in (1) is exactly $`\tfrac12\ln|\mathop{\mathrm{disc}}P_b/\mathop{\mathrm{disc}}P_a|`$. No coverage assumption enters (1) itself.

## A bound for every finite row quotient

Let $R$ be any finite ring generated over $\mathbb Z$ by a unit $y$, for example (9) when the degrees agree. Put $`Q=|R|`$. If $Q=1$ every width covers $R$. Otherwise let $`R_i`$ be the additive span of $1,y,\ldots,y^{i-1}$, with $`R_0=0`$. Let $D$ be the first $i$ with $`R_i=R`$, and set $`a_i=[R_i:R_{i-1}]`$ for $1\le i\le D$. All $`a_i\ge2`$ since equality of successive groups would make the earlier group stable under $y$ and contain $1$.

For $m\ge D$, put $t=\lfloor m/D\rfloor$ and

~~~math
   B_t(a)=\sum_{k=0}^{a-1}\cos^{2t}(\pi k/a).
~~~

Then

~~~math
 \boxed{\displaystyle
    |A_m(y)|\ge \frac{Q}{\prod_{i=1}^D B_t(a_i)},\qquad
                 B_t(a)\le 1+C a/\sqrt t .}                         \tag{10}
~~~

In particular $`S_m(y)\ge\sum_i\ln\min(a_i,\sqrt t)-O(D)`$. If the product in (10) is strictly below two, then $`A_{2m}(y)=R`$. Indeed $`A_m(y)`$ and $`y^m A_m(y)`$ each have size greater than $Q/2$, so their sum is all of $R$.

To prove (10), use independent fair bits on the first $Dt$ positions, and write $P$ for the probability that two independent readings agree. By character orthogonality and Hölder's inequality on $t$ consecutive blocks of length $D$,

~~~math
   QP=\sum_\chi\prod_{j=0}^{Dt-1}\cos^2(\pi\chi(y^j))
       \le \sum_\chi\prod_{j=0}^{D-1}\cos^{2t}(\pi\chi(y^j)).
~~~

Here $\chi$ runs over homomorphisms $R\to\mathbb R/\mathbb Z$ of additive groups. Multiplication by $y^D$ permutes the characters, so the $t$ Hölder factors agree. Every character of $`R_{i-1}`$ extends to $`R_i`$ in exactly $`a_i`$ ways. Its values on $y^{i-1}$ are the $`a_i`$ solutions of the prescribed equation for $`a_i\chi(y^{i-1})`$ in $\mathbb R/\mathbb Z$, equally spaced by $`1/a_i`$. Summing $\cos^{2t}(\pi u)$ on a translate of this grid costs at most $`B_t(a_i)`$ since its Fourier coefficients are nonnegative by the binomial expansion. Sum over the extensions successively from $i=D$ down to $1$. This gives $`QP\le\prod_i B_t(a_i)`$, and Cauchy–Schwarz gives $`|A_m(y)|\ge1/P`$. Finally $`\cos^{2t}(\pi u)\le e^{-4t\|u\|^2}`$ with distance to the nearest integer, by $`|\sin(\pi u)|\ge2\|u\|`$. Comparison with the Gaussian integral gives the second bound in (10).

## Linear growth and coverage by compression

Keep $Q>1$ and $t=\lfloor m/D\rfloor$, now allowing $t=0$. Counting the support directly gives

~~~math
 \boxed{\displaystyle
     |A_m(y)|\ge \prod_{i=1}^D\frac{a_i(t+1)}{a_i+t},
     \qquad
     \left(\frac{|A_m(y)|}{Q}\right)^{1/D}
          \ge 1-\left(\frac{a_1}{a_1+1}\right)^{t+1}.}               \tag{11}
~~~

The first bound gives $`S_m(y)\ge\sum_i\ln\min(a_i,t+1)-D\ln2`$. The second gives **full coverage** at width $2m$ when $`t+1>(a_1+1)\ln(2D)`$. Indeed the power in (11) is then less than $1/(2D)$, so $`|A_m(y)|>Q/2`$ and the argument after (10) applies.

### Adding one block

Let $A$ be a nonempty subset of $R$ and $`B=\sum_{i=1}^D\{0,b_i\}`$ with $`b_i=y^{l+i-1}`$ for some $l\ge0$. The successive indices for the ordered generators $`b_i`$ are $`a_i`$ since $y$ is a unit. We claim there are numbers $`0\le h_i\le\ln a_i`$ with

~~~math
       \sum_i h_i=\ln|A|,\qquad
       \ln|A+B|\ge\sum_i f_{a_i}(h_i),\qquad
       f_a(h)=\ln\frac{1+e^h}{1+1/a}.                                 \tag{12}
~~~

First compress every fiber of $A$ over $`R/\langle b_1\rangle`$ to an initial interval of the same size in $`\mathbb Z/a_1`$. Work in the direct product of this cyclic group and the quotient, replacing $`b_1`$ by the first coordinate vector and all later generators by their images in the quotient. This cannot increase the sumset size. In each output fiber the contributions from individual nonempty input fibers of sizes $v$ have sizes at least $`\min(v+1,a_1)`$ before compression. Afterwards they are nested intervals of exactly these sizes. Repeat in the remaining quotient, keeping all earlier coordinates fixed when compressing. Earlier intervals remain initial since inclusion of fibers is preserved. This gives a coordinatewise down-set $`C\subseteq\prod_i\{0,\ldots,a_i-1\}`$ of size $`|A|`$, with

~~~math
          |A+B|\ge |C+\{0,1\}^D\bmod (a_i)_i|
                      \ge \frac{|C+\{0,1\}^D|}{\prod_i(1+1/a_i)}.
~~~

The last numerator uses ordinary integer addition. The expanded set is still a down-set. Reducing coordinate $i$ modulo $`a_i`$ simply deletes the slice at $`a_i`$, contained after translation in each of the preceding $`a_i`$ slices.

Let $X$ be uniform on $C$ and use Shannon entropy in nats, $`h_i=H(X_i\mid X_1,\ldots,X_{i-1})`$. To bound the integer expansion, any finite integer-valued variable $V$ admits a random choice $`W\in\{V,V+1\}`$ with $H(W)\ge\ln(1+e^{H(V)})$. Indeed take $Z=V+U$ for independent uniform $U$ on $[0,1)$, let $F$ be its distribution function and use $W=\lfloor Z+F(Z)\rfloor$. On each interval of mass $`p_v=\Pr(V=v)>0`$ the increasing map $z\mapsto z+F(z)$ has slope $`1+p_v`$. Thus the differential entropy of its output is $`\sum_v p_v\ln(1+1/p_v)\ge\ln(1+e^{H(V)})`$ by convexity of $\ln(1+e^x)$. Taking the floor can only increase this entropy by Jensen's inequality on unit intervals.

Apply the choice to each coordinate conditional on earlier input coordinates, using independent auxiliary uniforms. Given the earlier inputs, earlier outputs are independent of the current output. The chain rule and Jensen therefore give $`H(W_1,\ldots,W_D)\ge\sum_i\ln(1+e^{h_i})`$. The output lies in the integer expansion, proving (12).

### Iterating the bound

Put $`g_a(k)=\ln(ak/(a+k-1))`$ for $k\ge1$. For $0\le h\le\ln a$,

~~~math
        f_a(h)\ge g_a(k+1)+\frac{k}{k+1}(h-g_a(k)).                    \tag{13}
~~~

Indeed the difference is minimized at $h=\ln\min(a,k)$ by differentiation. For $a\ge k$ the required inequality there is

~~~math
       \frac{\ln(1+(k-1)/a)}{k+1}
                 \ge \ln\left(1+\frac{k-1}{a(a+k)}\right).
~~~

Use $2u/(2+u)\le\ln(1+u)\le u$ for $u\ge0$ and $2a(a+k)\ge(k+1)(2a+k-1)$, whose difference is $(k-1)^2$ at $a=k$ and increases thereafter. For $a\le k$ the same left side must dominate $\ln(1+(a-1)/(k(a+k)))$. This is weakest at $a=k$. Summing (13) in (12) and adding successive blocks starting from $`A=\{0\}`$ and $`g_a(1)=0`$ proves the first bound in (11) after $t$ blocks.

For the second bound put $`x_i=h_i-\ln a_i\le0`$. Since $`a_1`$ is the additive order of $1$, every $`a_i\le a_1`$. Thus

~~~math
    f_{a_i}(h_i)-\ln a_i=\ln\frac{1+a_i e^{x_i}}{1+a_i}
                       \ge\ln\frac{1+a_1 e^{x_i}}{1+a_1}.
~~~

By convexity in $`x_i`$, (12) gives $`u(A+B)\ge(1+a_1u(A))/(1+a_1)`$ for $`u(A)=(|A|/Q)^{1/D}`$. Iterate from $`u(\{0\})=Q^{-1/D}\ge1/a_1`$ and retain the first $Dt$ positions. This proves (11).
