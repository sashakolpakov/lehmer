# How forward and reversed integer readings bound the original binary collisions

For $p$ prime, let $Y=W(y)$ be the ordinary endpoint of a fair binary word $W(T)=\sum_{j<n} B_jT^j$ at $y\in\mathbb F_p^\times$. Write $H_2(Y)=-\ln\Pr(Y=Y')$ and $H_\infty(Y)=-\ln\max_z\Pr(Y=z)$. Fix an integer base $b\ge2$. Suppose the endpoint determines both
$$
  W(b)\bmod q_f,\qquad W(b^{-1})\bmod q_r
$$
for positive integers $q_f,q_r$ coprime to $b$. Here $b^{-1}$ in the second observation is the inverse modulo $q_r$. These are readings of exactly the same word, the second being its ordinary reversed base-$b$ reading times a fixed unit. For an entirely finite test take the respective gcds of $|F(b)|$ and $|b^{n-1}F(1/b)|$ over all signed differences of pairs with equal endpoint, or take any coprime-to-$b$ divisors of those gcds. If there is no nonzero difference then all $2^n$ endpoints are distinct. If all differences are divisible by a monic reciprocal unit polynomial $P$ over the integers, one may take $q_f=q_r=|P(b)|$. This is coprime to $b$ and either sign of reciprocity suffices.

Take any $m,k\ge1$ with $km\le n$. Put $U=(b^m-1)/(b-1)$ and
$$
 L=\left(1+\left\lfloor kU/q_f\right\rfloor\right)
   \left(1+\left\lfloor kU/q_r\right\rfloor\right),\qquad
 c_k=4^{-k}\binom{2k}{k}.
$$
For $k\le b^2-b$ we have
$$
 \ln |S_n(y)|\ge H_2(Y)\ge m\ln(1/c_k)-\ln L.                       \tag{1}
$$
With $2km\le n$ the same bound applies to $H_\infty(Y)$. For instance, two blocks at $b=2$ give at least $(8/3)^m/9$ endpoints whenever both moduli are at least $2^m-1$. Each single reading by itself can distinguish only about $2^m$ possibilities when its modulus has that size. No arithmetic condition on the orders of two modulo these moduli is imposed.

## Recovering an entire vector of column sums

The least possible maximum absolute coefficient of a nonzero integral polynomial $D$ vanishing at both $b$ and $1/b$ is exactly $b^2-b+1$. Indeed $D$ is a multiple over $\mathbb Z[T]$ of the primitive product
$$
 A(T)=(T-b)(bT-1)=bT^2-(b^2+1)T+b.
$$
For a nonzero finitely supported integer cofactor $V$, write $M=\max_j |V_j|$. At a signed maximum in $V$ the corresponding central coefficient of $AV$ has modulus at least $(b-1)^2M$. In fact at an edge of a longest plateau attaining this signed maximum the bound is strict, since one neighbor differs and the other cannot exceed the maximum. If $\|D\|_\infty\le b^2-b$, this implies $M<b/(b-1)$ and therefore $M=1$. At the first nonzero coefficient of $V$, the preceding neighbor is zero and the following one has modulus at most one. The central output coefficient has modulus at least $b^2+1-b$, a contradiction. Conversely $A(T)(1+T)$ attains this height.

In a single block of $m$ sites let $Z$ denote the pair of integer readings (forward and reversed). For $k\le b^2-b$, the sum of $k$ independent copies of $Z$ determines the sum of the $k$ bits in **each** column. Two candidate column sums differ by a polynomial of height at most $k$. Equal forward and reversed readings give roots $b,1/b$, so that polynomial is zero. Conversely identical columns give identical readings. The self-collision probability is exactly $c_k^m$, since two independent $\operatorname{Bin}(k,1/2)$ variables agree with probability $c_k$. In particular the ordinary bit-reversal graph $\{(x,\mathrm{rev}_m x):0\le x<2^m\}$ has exactly $6^m$ ordered solutions to $z_1+z_2=z_3+z_4$. Its integer sumset has exactly $3^m$ points. The graph is a scaled binary Hammersley point set. [Definition of the two-dimensional Hammersley points](https://www.numdam.org/item/JTNB_2006__18_1_203_0.pdf)

## Why the estimate holds for consecutive blocks and arbitrary moduli

Let $G=\mathbb Z/q_f\times\mathbb Z/q_r$. Use the map $W\mapsto(W(b),W(1/b))$ in $G$ and denote the single $m$-block law by $\nu$. Multiplying the second coordinate by $b^{m-1}$ restores the reversed integer reading before reduction. In the sum of $k$ independent copies, each integer coordinate lies in $[0,kU]$. Reduction can identify at most $L$ integer pairs. Cauchy–Schwarz on each fiber gives
$$
  \Pr[Z_1+\cdots+Z_k=Z'_1+\cdots+Z'_k\ \bmod(q_f,q_r)]\le L c_k^m .
$$
In the actual consecutive blocks the $j$th copy of $\nu$ is transformed by the automorphism $(x,z)\mapsto(b^{jm}x,b^{-jm}z)$. Parseval and Hölder bound the collision probability of the convolution of these $k$ transformed copies by $|G|^{-1}\sum_\chi |\widehat\nu(\chi)|^{2k}$, the collision probability of the sum of $k$ identical copies. Extra independent digits can only decrease the collision probability. Equality of the prime endpoints implies equality in $G$, proving (1). With $2k$ copies, Fourier inversion and Hölder give the same upper bound for the peak probability. The argument uses the quotient only at the original width $n$.

One estimate also works at larger $k$. With $\Theta(v)=\sum_{j\in\mathbb Z} e^{-v j^2}$, the right side of (1) can be replaced for any $k$ by
$$
 m\ln(1/c_k)-(m-2)_+\ln\Theta\!\left((b-1)^4/(2k)\right)-\ln L.       \tag{2}
$$
Indeed the difference $D_i$ of two fair column sums has mass at $h$ divided by its mass at zero bounded by $\exp[-h^2/(2k)]$. For $1\le h\le k$ use the binomial ratio $\prod_{j=1}^h(k+1-j)/(k+j)$ and $\ln((k+j)/(k+1-j))\ge(2j-1)/(2k)$. Every permissible integer difference is $AV$ with $\deg V<m-2$. By Parseval, $\|AV\|_2\ge (b-1)^2\|V\|_2$ since $|A(e^{it})|=|b-e^{it}|^2$. Summing the Gaussian bound over integer cofactors gives (2); if $m\le2$ the only difference is zero. For $k$ of order $b^4$ the result is $2m\ln b-O(m)-\ln L$ for the collision entropy. This quantifies the cost of observing both residues from the same sites.

## One more site bounds every linear congruence of the two readings

A coupled congruence can exist even if both individual gcds are one. To cover all such congruences let $L_j\subset\mathbb Z^2$ be the integer span of the vectors $(F(b),b^{j-1}F(1/b))$ over all equal-endpoint differences of width $j$ at the actual prime. The quotient $\mathbb Z^2/L_j$ captures every additive congruence of the forward and reversed integer readings determined by that endpoint. Let $a_j,c_j$ be the positive gcds of the two coordinate lists whenever there is a nonzero relation.

If there is a nonzero relation at width $j$, the next lattice has full rank and
$$
 a_{j+1}c_{j+1}\ \le\ [\mathbb Z^2:L_{j+1}]\ \le\ (b^2-1)a_jc_j.       \tag{3}
$$
Indeed every old pair $(u,v)$ yields $(u,bv)$ and $(bu,v)$ by zero padding at the two ends. The subgroup generated by these padded pairs lies in $a_j\mathbb Z\times c_j\mathbb Z$. On dividing the two coordinates by their gcds, its projections are each the whole of $\mathbb Z$. The combinations $b(bu,v)-(u,bv)$ and $b(u,bv)-(bu,v)$ show it contains $(b^2-1)\mathbb Z^2$ after normalization. In $(\mathbb Z/(b^2-1))^2$ it consequently has index at most $b^2-1$, since it projects onto the first factor. Adding the genuinely new differences can only lower the index. The opposite inequality follows from the coordinate gcds at width $j+1$.

In particular, let $g$ be the width of the first nonzero signed return. For all $n\ge g+1$,
$$
 [\mathbb Z^2:L_n]\ \le\ (b^2-1)\left((b^g-1)/(b-1)\right)^2.         \tag{4}
$$
One first-width return, padded at opposite ends, bounds each individual gcd at width $n-1$ by $(b^g-1)/(b-1)$. Neither evaluation of a nonzero signed word can vanish as an integer at $b$ or $1/b$, by domination at its leading or trailing occupied site. Thus (3) applies. For a fixed base, when $g=o(n)$ the **entire quotient**, including any coupled linear congruences, has only $\exp(o(n))$ possible labels. This gives a limitation of the method at precisely the widths left by the [shortest-return estimate](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md). It makes no assumption about algebraic lifts.

For $j+1\ge2$ the integer span $A_{j+1}$ of all binary reading pairs has the single congruence $v\equiv b^j u\bmod (b^2-1)$. Every column satisfies this congruence, and the index $b^2-1$ follows from the two-point evaluation formula below. Consequently the number of elements in the full group of reading labels lies between
$$
 \frac{a_{j+1}c_{j+1}}{\gcd(a_{j+1},c_{j+1},b^2-1)}
 \ \le\ [A_{j+1}:L_{j+1}]\ \le\ a_j c_j .
$$
For the lower bound, project onto the two individual gcd quotients. Two residues there lift to $A_{j+1}$ if and only if their congruence holds modulo $\gcd(a_{j+1},c_{j+1},b^2-1)$, using that $b$ is a unit modulo $b^2-1$. For the upper bound divide (3) by $b^2-1$. In particular if both individual gcds are one at width $j$, **every joint additive congruence is already trivial at width $j+1$**. The index counts the ambient group generated by possible labels; an individual word need not attain every group element.

## All rational readings together, including coupled congruences

In fact (4) loses a factor $b^2-1$ when counting **attainable labels**. The same cancellation holds for arbitrarily many distinct rational readings. Take $s$ reduced pairs $(a_i,b_i)$ representing distinct rational numbers with $b_i>0$. At width $n$, read a binary word by the integers
$$
 z_i(W)=\sum_{j<n} W_j a_i^j b_i^{n-1-j}.
$$
Allow any abelian group and any homomorphism from the integer span of these reading vectors to that group whose value is determined by the prime endpoint. This includes simultaneous separate congruences and all linear combinations of readings. For a signed return $F$ of width $g$, let $F_h(X,Y)=Y^{g-1}F(X/Y)$. If $n\ge g+s-1$ and $F_h(a_i,b_i)\ne0$ at all the chosen pairs, the number of attainable labels is at most
$$
                    \prod_{i=1}^s |F_h(a_i,b_i)|.                        \tag{5}
$$
This upper bound counts exactly the index imposed by the shifts of $F$ alone. In particular for any fixed collection of fixed bases it is $\exp(O(g))$. If all heights are at most $B\ge2$, the logarithm is at most $s((g-1)\ln B+\ln g)$. There is no penalty involving pairwise distances of the chosen rational points. Thus even an increasing family with $sg\ln(2B)=o(n)$ has only $\exp(o(n))$ possible joint labels once the width condition holds.

For the proof write $E_M$ for the image lattice in $\mathbb Z^s$ of all homogeneous integer forms of degree $M$ evaluated on these primitive pairs. For $M\ge s-1$ its index is
$$
 [\mathbb Z^s:E_M]=\prod_{i<j}|a_i b_j-a_j b_i|.
$$
To see this, project onto the first $s-1$ coordinates. Forms in the kernel of that evaluation are precisely the multiples of $\prod_{i<s}(b_iX-a_iY)$ by integral homogeneous forms, by Gauss's lemma. The residual degree is nonnegative. Its forms attain every integer at the last primitive pair, using a power of an integer linear form taking the value one there. This computes the index contributed by the last coordinate; induction gives the formula, including degree zero at $s=1$.

The span of all binary readings is $E_{n-1}$ since individual sites are available. Translates of $F$ padded inside the same width have reading vectors generating $\operatorname{diag}(F_h(a_i,b_i))E_{n-g}$. Every such vector is killed by the observed label, since a signed return is a difference of binary words with the same prime endpoint. Taking the relative index of these two lattices cancels the same product of pairwise determinants and gives (5).

A shortest return has leading and constant coefficients of magnitude one. Its only possible rational roots are $1$ and $-1$. If one or both occur among the requested readings and are roots, let $J$ be those indices and let $Q_0$ be the product of their primitive linear forms (the empty product is one). First record the exact readings at $J$, each of which takes at most $n+1$ values. Differences of words with the same readings there are integral multiples of $Q_0$ by Gauss's lemma. On the other coordinates their vectors therefore belong to $\operatorname{diag}(Q_0(a_i,b_i))E_{n-1-|J|}$, now for the remaining points. Taking the relative index of the shifted returns as before gives the upper bound
$$
           (n+1)^{|J|}\prod_{i\notin J}|(F_h/Q_0)(a_i,b_i)|.
$$
For fixed rational points this is still subexponential if $g=o(n)$. In particular the failure of a fixed number of fixed-base congruences in this regime survives adding exact Hamming weights and alternating sums.

## Exact cyclic counts at $q=2^m-1$

Let $m\ge3$ be odd and $q=2^m-1$. In the group of the two modular readings take a word with $2m$ bits in base two. Then its support, collision probability and largest point mass are exactly
$$
 3^m-2^m,\qquad
 \frac{6^m+2\cdot4^m+2}{16^m},\qquad
 \frac{2^m+2}{4^m},                                                    \tag{6}
$$
respectively. Thus the two-block collision exponent $\ln(8/3)$ in (1) is sharp for the pair of readings itself. The largest fiber carries far more mass than the collision probability at this width. More information may remain in the original prime endpoint.

Each digit of the second block has the same two multipliers as the corresponding digit of the first. The input reduces to $m$ independent ternary column sums with probabilities $(1/4,1/2,1/4)$. To identify their possible equivalences let $T$ be the cyclic shift on $\mathbb Z^m$ and set $K=5I-2(T+T^{-1})=(2I-T)(2I-T^{-1})$. Its image lattice is contained in the kernel of the two readings, and its index is $(2^m-1)^2$. This follows from $\det(2I-T)=2^m-1$ and the same formula for the inverse shift. The two readings map onto the entire pair group: the columns $(1,1)$ and $(2,1/2)$ have determinant $-3/2$ invertible modulo $q$ since $m$ is odd. Equality of the two indices identifies the kernel exactly.

If $D=KV$ is a difference of two ternary column sequences, then $\|D\|_\infty\le2$. The maximum principle gives $\|V\|_\infty\le2$. If a coordinate equals $2$, both neighbors must equal $2$ to keep that output within two, and the same applies to $-2$. Otherwise the values are in $\{-1,0,1\}$. At a coordinate equal to one both neighbors must be one because $5-2(V_{j-1}+V_{j+1})\le2$. The negative case follows by symmetry. Thus every possible difference is constant, and every constant difference belongs to the kernel. A ternary class has a unique representative with minimum digit zero, giving $3^m-2^m$ classes. The probabilities for a difference digit $-2,-1,0,1,2$ are $(1,4,6,4,1)/16$, so summing over constant differences gives (6). The class of the three constant words has mass $(2^m+2)/4^m$. A nonconstant two-representative class has mass $(2^a+2^{m-a})/4^m$ for $0<a<m$, and a singleton class has at most $2^m/4^m$.

## Width for a nearly uniform pair, and a family attaining it

In base two fix odd $q_f,q_r$, let $G$ be the subgroup generated by $(2^i,2^{-i})$ in their product, put $D=|G|$ and $E=\operatorname{lcm}(q_f,q_r)$. Let $\mu_N$ be the law of this pair on $N$ sites. For $L=2\lceil\log_2(8E)\rceil+4$ and $N\ge tL$,
$$
 \max_{z\in G}|D\mu_N(z)-1|\le\Theta(2t/81)^{L-2}-1.                  \tag{7}
$$
In particular width $O(\ln(2E)(\ln\ln(3E)+\ln(2/\epsilon)))$ suffices for relative error $\epsilon\in(0,1)$. If the original endpoint determines the readings at this width, it has at least $D$ points as soon as the right side is below one.

For an additive character of $G$ choose its phase $x_i\in[-1/2,1/2)$ at each site. Its $L-2$ carries $2x_i-5x_{i+1}+2x_{i+2}$ are integers and distinguish all characters. In fact equal carry lists make the differences $z_i$ of two sequences solve a real recurrence with roots $2,1/2$. Since $|z_0|,|z_{L-1}|\le1$, solving for the two coefficients gives $|z_i|\le 3(2^{-i}+2^{i-(L-1)})$. In the two central positions this is below $1/E$, hence zero. These two site vectors generate $G$: the same recurrence holds in $G$ and division by two is an integral scalar modulo the odd number $E$. Taking the squared Euclidean norm of the carries costs at most $81\sum_i x_i^2$ by the triangle inequality. The character product is bounded by $\prod_i|\cos(\pi x_i)|\le \exp(-2\sum_i x_i^2)$. Hölder over the $t$ consecutive blocks permuted by the site shift, followed by summation over the distinct nonzero integer carry lists, yields (7) by Fourier inversion.

The extra factor $\ln\ln E$ is necessary in general, although a single forward reading is within relative error $q/2^N$ of uniform modulo $q$. Take the equal moduli $q=2^m-1$ for odd $m\ge3$, so $G=(\mathbb Z/q)^2$. The frequency $(2^{m-1},-2^{m-1})$ and its $m-1$ further rotations by $(2,2^{-1})$ are distinct. In one period the phase at zero vanishes; at $1\le i<m$ the other phases have representatives $(2^{i-1}-2^{m-1-i})/q$. All have magnitude at most $1/4$, and their squared sum is at most $2(4^{m-1}-1)/(3q^2)<1/4$. The product of their cosine moduli is at least $c=\exp(-\pi^2/4)>0$, using $\ln\cos(\pi x)\ge-\pi^2x^2$ on this interval. An incomplete period has product at least $c$ as well. Parseval therefore gives
$$
 D\max_z\mu_N(z)\ge D\sum_z\mu_N(z)^2
             \ge 1+m c^{2\lceil N/m\rceil}.
$$
Relative error at most $\epsilon$ requires $N\gg m\ln(m/\epsilon)-O(m)$. This is a lower bound on the width needed for nearly uniform point probabilities in the pair group. The exponential support count at two blocks was already given by (6).

The obstruction in using (1) to prove Lehmer is arithmetic. One needs sufficiently large compatible moduli, or another source of information when these moduli are small. For instance at the eligible mark $p=5503$, $y=2741$, the width-12 prime support has 3019 elements while the base-two forward gcd equals one. This already prevents using two large moduli there. [Exact prime calculation](how-many-neutral-directions-add-to-real-binary-growth-at-a-finite-width.md) · [Earlier single and simultaneous integer readings](how-fair-bits-fill-several-integer-folds-of-the-same-subset-sum.md)

## An example covering every joint residue inside an eligible prime field observation

Let $P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ be Lehmer's polynomial. At the prime $p=2^{89}-1$ take $y=73305401628558440997814828$. Direct modular calculations give $P(y)=0$ and multiplicative order $(p-1)/2$. The original width is $n=88$. Every signed return there is divisible by $P$ over the integers: if the resultant is nonzero, its absolute value is at most $88^{10}(6/5)^{87}<p$ and reduction at $y$ would make it divisible by $p$. To verify the measure bound, $P$ is irreducible and reciprocal with trace polynomial $Z^5+Z^4-5Z^3-5Z^2+4Z+3$. Sturm counts give four roots in $(-2,2)$ and one in $(2,61/30)$, where $61/30=6/5+5/6$. Thus $M(P)<6/5$.

Since $P(2)=1291$, the prime endpoint determines both readings modulo 1291. This pair observation takes 148,592 values at width 18, takes 1,666,641 at width 26 and reaches all $1291^2=1,666,681$ values at width 27. These are lower bounds on the number of original prime endpoints. Compute them exactly starting with the singleton $(0,0)$ and adjoining its current set translated by $(2^j,646^j)$ modulo 1291 at site $j$. Padding by zeros shows full joint coverage persists through width 88. Here the first collision has width eleven since $P$ itself is signed and has degree ten, and the shifts of $P$ impose the upper bound $1291^2$ in (5). Thus the ceiling is attained for the compatible observation at this eligible mark.

Exact enumeration checked both parts of (1) at 859 settings where the finite bound is nontrivial, for bases $2,3,4$, block lengths up to five and individual moduli selected from $5,7,11,23,37$. The three exact cyclic statistics in (6) were checked at $m=3,5,7,9$. Hermite normal forms gave the stated homogeneous evaluation index in 294 samples with up to four rational points. The integer carry test in (7) distinguished all 4,603 characters across 49 pairs of odd moduli.
