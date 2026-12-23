# Binary counts for polynomial matrices at a minimum

## An estimate in any prime cycle

Work first with any prime $p$, any $`x\in\mathbb F_p^\times`$ and any positive $n$. Use natural logarithms. Define

~~~math
 A_v=\sum_{i=0}^{v-1}\{0,x^i\},\quad S_v=\ln|A_v|,\qquad
 A=A_n,\quad S=S_n,\quad g(c)=\ln|A+cA|-S,\quad K=g(1).
~~~

Consider $r$ simultaneous outputs from $m$ independent inputs in $A$. Let $1\le h\le n$, $V=x^h$ and let $P(Z)$ be an $r$ by $m$ matrix over $`\mathbb F_p[Z]`$ with degree at most $q$. Suppose each scalar coefficient $c$ satisfies $g(c)\le\tau$. Write $L=2+m+r+q$.

Take $`u=\mathop{\mathrm{rank}}P(V)`$ and retain any $u$ rows independent at $V$. In their rational row space over $`\mathbb F_p(Z)`$ take a basis of the module of **all polynomial rows** in that space, with linearly independent leading coefficient vectors. We construct one below. Denote its row degrees by $`\delta_i`$ and put $`D=\sum_i\delta_i`$. In particular $D\le uq$. If $Dh\le n$, then

~~~math
 \boxed{\displaystyle
   \ln |P(V)A^m|=\sum_{i=1}^u S_{n+\delta_i h}
                      +O\big(L^{40}(K+\tau)\big).}                     \tag{1}
~~~

The constant is absolute. The log of the largest fiber is $mS$ minus the displayed sum with the same error. Indeed the average fiber gives one direction. Adding a point of a fixed largest fiber to one representative per output gives an injection into $(2A)^m$. Applying the matrix to the sum recovers the output up to a fixed translation. For inputs uniform on $A^m$ every Rényi entropy of the output of order in $[0,\infty]$ therefore has the same estimate as (1), by the support size and the largest point mass. This uses the uniform distribution on distinct values of each word.

For the retained matrix $D$ is the maximum degree of a nonzero maximal minor minus the degree of the gcd of those minors. In particular for $P=[I\mid M(Z)]$, $D$ is the largest degree of **any** minor of $M$, including the empty minor. For instance

~~~math
                   M=\begin{pmatrix}Z^q&Z^{q-1}\\ Z&1\end{pmatrix},
                   \qquad q\ge2
~~~

gives $D=q$, with degrees $q-1,1$ after subtracting $Z^{q-1}$ times the second row of $P$ from the first. For a single nonzero polynomial $f$ of degree $q$ the row $[1,f]$ gives

~~~math
       \ln|A+f(x^h)A|=S_{n+qh}+O\big((5+q)^{40}(K+\tau)\big)
                  \qquad(qh\le n).                                    \tag{2}
~~~

The estimate can rule out $f(x^h)=0$ even if its coefficients depend on the binary set itself. All the estimates above hold before any minimization.

## Controlling coefficients in linear systems

The binary set is centrally symmetric. Thus $g(-c)=g(c)$, $g(0)=0$, and $g(c^{-1})=g(c)$ for $c\ne0$. Also $g(cd)\le g(c)+g(d)$ by the Ruzsa triangle inequality with middle set $cA$ when $c\ne0$. The triangle inequality follows by choosing one pair per difference and inserting each possible middle element to split it into two differences.

For any $j\ge1$ we have $`\ln |j A|\le S+jK`$, where $j A$ denotes the sum of $j$ copies. Here are details. Take a nonempty $X\subseteq A$ minimizing $`|X+A|/|X|=\lambda\le e^K`$. Then $`|C+X+A|\le\lambda|C+X|`$ for every finite $C$. On adjoining a translate $c+X$ to the union, let $X'$ be the part of $X$ whose translate was already covered. The increase after adding $A$ is at most $`|X+A|-|X'+A|\le\lambda(|X|-|X'|)`$. Summing and iterating proves the bound.

Cover $cA$ by at most $e^{g(c)}$ translates of $A-A$ by taking a maximal disjoint family of translates of $A$ centered in $cA$. It follows for any list that

~~~math
          \ln\left|A+\sum_{i=1}^j c_i A\right|
                  \le S+\sum_i g(c_i)+(2j+1)K .                       \tag{3}
~~~

This also bounds $`g(\sum c_i)`$ after subtracting $S$. For $n\le v\le2n$ the analogues of $g(c)$ and $K$ with $`A_v`$ are $O(g(c)+K)$ and $O(K)$. Indeed $`A_v\subseteq A+x^{v-n}A`$ and **each** of the two sets on the right occurs separately as a summand of $`A_v`$. Cover $`cA_v`$ by at most $e^{2g(c)}$ translates of $(A-A)+x^{v-n}(A-A)$. To add $A-A$ to any sum containing $A$ as a summand costs a factor at most $`|4A|/|A|`$. Indeed if $C$ denotes the remaining sum, fix one representation $y=c+a+b$ of each new element with $c\in C$, $a\in A$, $b\in A-A$. For $z\in A$ the map $(y,z)\mapsto(c+z,a+b-z)$ injects into $(C+A)\times(2A-2A)$ by taking the sum and then recovering $z$. Central symmetry gives $`|2A-2A|=|4A|`$. The same argument applies to the scaled summand.

Let $B$ be an invertible $t$ by $t$ matrix over $`\mathbb F_p`$ with $g$ at most $\tau$ on its entries. Apply (3) by rows. Then

~~~math
       |A^t+B^{-1}A^t|=|BA^t+A^t|
                   \le \exp(tS+O(t^2(K+\tau))).
~~~

For any entry $b$ of $B^{-1}$ the left side is at least $`|A|^{t-1}|A+bA|`$. Keep just the corresponding input coordinate of $B^{-1}$ and, for each value of the chosen output, vary the other free coordinates of $A^t$. Hence

~~~math
                      g(b)\ll t^2(K+\tau).                            \tag{4}
~~~

A homogeneous system with $t$ unknowns and coefficients of cost at most $\tau$ has a basis of solutions with the same cost bound (4). Take independent equations with pivot block $`B_0`$ and free block $F$. Use the last columns of the inverse of the block matrix with top blocks $`B_0,F`$ and bottom blocks $0,I$. The dependence is polynomial in the number of unknowns regardless of the number of equations.

## Obtaining the polynomial rows with a controlled cost

There is nothing to prove if $u=0$. Retain the independent rows as above and call this matrix $`P_0`$. Dropping the other rows preserves the image size at $V$. Write $\mathcal L$ for the rational row space of $`P_0`$. To find its polynomial rows of bounded degree we solve two successive families of linear systems.

First solve $`P_0 z=0`$ for polynomial columns of degree at most $uq$. Such solutions span the whole right kernel over $`\mathbb F_p(Z)`$. Indeed take a nonsingular pivot minor and clear its determinant in the usual free-coordinate solutions. By (4) the bounded degree solution space has an $`\mathbb F_p`$-basis of coefficient cost $O(L^6(K+\tau))$, since there are $m(uq+1)$ unknowns. Next, for each $0\le l\le q$, solve $v z=0$ for every such basis column, with polynomial row $v$ of degree at most $l$. These are exactly the degree-bounded rows in $\mathcal L$. There are $m(l+1)$ unknowns, so a basis can be taken with coefficient cost $O(L^{10}(K+\tau))$.

Project the latter spaces to the coefficient of $Z^l$. These images are nested by multiplication by $Z$. At each $l$ extend the previously selected leading vectors to a basis of the new image, selecting the extensions from the computed basis and keeping their polynomial lifts. The resulting matrix $R$ has independent leading rows, so its rows are independent over the rational function field by taking top coefficients after clearing denominators. Every row of $`P_0`$ is in its polynomial span by successively canceling leading coefficients. Thus it has exactly $u$ rows. The leading vector of any row in $\mathcal L$ of higher polynomial degree belongs to the same final leading span, since otherwise we obtain $u+1$ independent rows. The same cancellation proves that $R$ generates all the polynomial rows in $\mathcal L$.

Write $`P_0=B(Z)R`$. The square matrix $B(V)$ is invertible by the choice of $`P_0`$, so we can count on $R(V)$. Some maximal minor of $R$ has degree $D$ by independence of the leading vectors. The maximal minors have gcd one. Otherwise, modulo an irreducible common divisor, a nontrivial row combination vanishes. Lift its coefficients and divide the resulting polynomial row by that divisor. The new row lies in the polynomial span of $R$, forcing all the lifted coefficients to be divisible by the divisor, a contradiction. This proves the minor formula for $D$ by multiplying the minors by $\det B(Z)$.

## A short right inverse that can be reused

For any positive integer $w\ge D$ there is a surjection

~~~math
   R:\ (\mathbb F_p[Z]_{\lt w})^m
                  \longrightarrow \prod_{i=1}^u\mathbb F_p[Z]_{\lt w+\delta_i},
                                                                         \tag{5}
~~~

where subscripts bound the polynomial degrees strictly. First there is an unrestricted polynomial solution for every target by Bézout on the maximal minors and the adjugates. Fix a pivot block with determinant $`d_0`$ of degree $D$. Reduce every nonpivot input modulo $`d_0`$ to a remainder of degree below $D$, using zero when $D=0$. The residual target still has a polynomial solution on the pivot block since the changes are multiples of $`d_0`$. Its entries have degree below $`w+\delta_i`$. The $i$-th column of the pivot adjugate has degree at most $`D-\delta_i`$. Thus after division by $`d_0`$ the pivot inputs have degree below $w$ as well.

Use only $w=\max(1,D)$ and write $t=uw+D$ for the target dimension. Choose $t$ independent scalar columns in (5), invert and fill the other coordinates by zero. The resulting linear right inverse has entries $c$ with

~~~math
                         g(c)\ll L^{16}(K+\tau)                       \tag{6}
~~~

by (4), as $t\ll L^3$.

The upper bound in (1) follows directly. Output $i$ is contained in a sum of at most $m(q+1)$ scalar multiples of $`A_{n+\delta_i h}`$, using the coefficients of row $i$ of $R$. Use (3) and the bounds for longer words, since $`\delta_i h\le n`$.

For the reverse bound take arbitrary binary representations for a tuple in $`\prod_i A_{n+\delta_i h}`$. Separate positions into residue classes $`0\le a<h`$. In residue $a$ the input length is $`k_a=\#\{0\le j<n:j\equiv a\bmod h\}\ge w`$, and the output lengths are $`k_a+\delta_i`$. After factoring out $x^a$ these are polynomials evaluated at $V$. Cover the input interval $`[0,k_a)`$ by length-$`w`$ intervals starting at the multiples of $w$ where they fit, and at $`k_a-w`$ if needed. At the same starts the intervals of length $`w+\delta_i`$ cover output $i$. Assign each output bit to one covering interval, zero it in the others, apply (5) separately at each start and add the shifted inputs.

For each input channel and fixed local input position, fix also the output channel and local output position in the right inverse. Its scalar contribution after summing over all starts and residues belongs to $cA$ for the corresponding entry $c$ in (6). Indeed the absolute input indices $a+h(\text{start}+\text{local position})$ are all distinct for that fixed position. Thus each input belongs to a fixed sum $`B_j`$ of at most $wt$ sets $cA$, independent of the number of intervals. By (3),

~~~math
                \ln|B_j-A|\le S+O(L^{21}(K+\tau)).
~~~

Write $`B'=\prod_j B_j`$. We have $`\prod_i A_{n+\delta_i h}\subseteq R(V) B'`$. For any linear map $f$ we have

~~~math
              |f(B')|\ |A|^m\le |f(A^m)|\ |B'-A^m|.
~~~

Choose a representative $b$ per output on $B'$ and send $(b,a)$ to $(f(a),b-a)$. This is injective since $f(b)$ is recovered. Applying this to $R(V)$ proves (1). The reuse of (6) is what keeps $n/h$ out of the error.

## No rank drop at the selected endpoints

Assume uniform exponential growth fails. Use the sequence of [endpoints (11)](the-shift-of-an-overlap-at-every-short-scale.md#endpoints-with-arbitrarily-small-relative-losses-over-three-doublings). Here $s=S/n\to0$, we minimize over $n^3$-bit primes with $`\mathop{\mathrm{ord}}_p(x)\ge n^3`$, and $h/n\asymp s^\beta$ for a sufficiently small absolute $\beta>0$. Write

~~~math
 b=\ln|(A-A)\cap x^{-n}(A-A)|,\qquad a=a_{i,j}\sim b/n=o(s)
~~~

for the overlap and the common slope correction there. By the [Poisson estimates (5), (7), (14)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#a-common-exponential-law-on-a-growing-interval) there are $\gamma>0$ and $M\asymp s^{-\beta/3}$ such that

~~~math
 \begin{aligned}
       K+\ln n &=o(s^\gamma ha),
       \\ S_{n+l}-S &=l(s-a)+o(s^\gamma ha)\qquad(0\le l\le Mh).
 \end{aligned}                                                        \tag{7}
~~~

Indeed the error $`s^\delta(2S-S_{2n})`$ in that comparison is $O(s^\delta b)=o(s^\gamma ha)$ by the [overlap comparison (2)](the-shift-of-an-overlap-at-every-short-scale.md), taking $`\beta+\gamma<\delta`$. The bound for $K$ also follows from (7) of the Poisson note at delay zero. The estimates hold for every winner simultaneously.

Take

~~~math
 0<\kappa<\min(\beta/10,\gamma/500),\qquad
 U=\{c\in\mathbb F_p:g(c)\le s^{\gamma/2}ha\}.
~~~

Then for **every** polynomial matrix as above with $L\le s^{-\kappa}$ and all scalar coefficients in $U$,

~~~math
 \boxed{\begin{aligned}
  \mathop{\mathrm{rank}}P(V)&=\mathop{\mathrm{rank}}_{\mathbb F_p(Z)}P(Z)=u,
  \\ \ln|P(V)A^m|&=uS+D h(s-a)+o(ha).
 \end{aligned}}                                                        \tag{8}
~~~

Here $D$ uses the formal matrix. Fix any $u$ independent formal rows first, and use all full-sized minors of that row submatrix. Different choices give the same $D$ because they have the same rational row space. For rank zero take $D=0$.

To prove rank preservation it suffices to show that every nonzero minor polynomial $f$ stays nonzero. The costs of its scalar coefficients are

~~~math
              O\big(L^{20}(K+s^{\gamma/2}ha)\big).                     \tag{9}
~~~

Here are details to avoid a factorial in this assertion. Write $E=K+s^{\gamma/2}ha$. Evaluate at the integers from zero to $L^2$, distinct modulo $p$ for large $n$ since $s\ge(\ln 2)/n$. The cost of each integer is $O(L^2 K)$ by (3), and that of each power through exponent $L^2$ is $O(L^4 K)$ by subadditivity on products. Thus all entries at any evaluation have cost $O(L^5 E)$. A nonsingular scalar submatrix can have its rows permuted so every leading principal block is invertible, by ordinary elimination with row pivots. The ratio of two successive leading determinants is the reciprocal of the bottom right entry of the larger block's inverse. Hence each such ratio has cost $O(L^7 E)$ by (4), and each determinant has cost $O(L^8 E)$ by the product bound. A zero determinant costs zero. Finally interpolate the degree at most $L^2$ polynomial using the Vandermonde inverse. Its entries have cost $O(L^8 E)$ by (4). Applying (3) and the product bound gives (9).

If $f(V)=0$, (2) and (9) give $`S_{n+(\deg f)h}-S=O(L^{100}E)=o(ha)`$, impossible by (7) for $\deg f\ge1$. A nonzero constant cannot vanish either. This proves the first line of (8). For the second, $D\le uq\le L^2\le M$ for large $n$, so (1) and (7) apply. The total error over all rows is still $o(ha)$.

## Distinct sums with freely chosen coefficients

For every integer $1\le t\le s^{-\kappa}$ the map

~~~math
          U^t\longrightarrow\mathbb F_p,\qquad
            (c_0,\ldots,c_{t-1})\longmapsto
                            \sum_{i=0}^{t-1} c_i x^{ih}                 \tag{10}
~~~

is injective. Indeed all differences of coefficients have cost $O(E)$ by (3). A collision between distinct vectors contradicts (2) and (7) just as above. More generally, two tuples whose last differing coordinate is $j\ge1$ give outputs differing by a scalar $y$ with $g(y)=jh(s-a)+o(ha)$. In particular one may choose the coefficient family after seeing the minimizing pair.

Both (8) and (10) are restrictions on what a failure of exponential growth would look like. A rank drop or a deviation of order $ha$ from the second line of (8) at one winner at every such small-rate endpoint would suffice. These formulas do not force that deviation.
