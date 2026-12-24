# The total nontorsion degree without counting heights

## A bound for the entire nontorsion part

For a monic polynomial $A$ write $`t_W(A)`$ for the log Euclidean volume of its first $W-\deg A$ coefficient shifts at ambient width $W$, using the Hermitian norm. This is zero for zero shifts and is nonnegative and nondecreasing in $W$ by orthogonalization at the leading coordinate.

Let $G\in\mathbb Z[T]$ be monic of degree $1\le D\le W/2$ with constant term $\pm1$. Let $f$ count its roots that are not roots of unity, **with multiplicity**. Suppose

~~~math
            t_W(G)\le X,\qquad s=X/W\to0,\qquad L=\ln(1/s).
~~~

**Theorem.** With an absolute implied constant,

~~~math
                \boxed{\displaystyle f\ll Xs^{1/3}/L.}              \tag{1}
~~~

This removes the height entropy hypothesis from the [earlier resultant bound](../2026-12-23/a-single-resultant-at-many-primes-and-the-entropy-of-the-heights.md#the-degree-estimate). The issue was that some powered roots might already belong to $G$. For each input root we follow successive powers until they leave the input. A separate argument with varying multiplicities controls what is lost on the input side of a resultant.

Write $`b_x`$ for the multiplicity of a distinct nontorsion root $x$ in $G$. We will use the [quadratic multiplicity bound (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots), which gives

~~~math
           D\le\sum_{G(x)=0}\mathop{\mathrm{mult}}_x(G)^2\ll X/L         \tag{2}
~~~

where the sum uses distinct positions including torsion. Indeed the bound first gives $D\ll X$ since $W\ge2D$, and then $\ln(W/D)\gg L$.

## Following a root to an output outside the input

For a prime $q$ form $`R_q`$ by [sorting the powered layers](../2026-12-23/the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#a-matching-at-every-place-above-the-prime). At each position $y$ put the multiplicities of the $q$ preimages under powering in decreasing order into columns $0,\ldots,q-1$. At step $j$ rotate the roots of column $i$ by $`\zeta_{q^j}^i`$ for a primitive $q^j$-th root of unity and sort the multiplicities at each position again. After [finitely many steps](../2026-12-23/the-cyclotomic-part-after-sorting-prime-rotations.md#the-multiplicities-at-each-step) only column zero is occupied. Its polynomial $`R_q`$ has degree $D$ and algebraic integer coefficients. Fix the rotations throughout. Sorting commutes with replacing every multiplicity $b$ by $`\mathbf1_{b\ge h}`$ at any positive integer $h$. Also a subset of a squarefree input gives a subset of its output, since order statistics are monotone. One can always carry out all the steps for $G$ on these smaller inputs.

Work at any place above $q$ in a common finite Galois field containing all roots and rotations. Normalize the valuation by $v(q)=1$. Write $[\bar x]$ for the Teichmüller lift of the residue of a unit $x$. All the roots here are units. We claim for every nontorsion $x$ of $G$ that

~~~math
   \boxed{\displaystyle
       \sum_{\substack{y\ {\rm distinct}\\R_q(y)=0,\ G(y)\ne0}}
                            v(x-y)\ \ge 1 .}                         \tag{3}
~~~

First note that a squarefree subset of inputs of common residue $c$ with $v(z-[c])\ge t>0$ gives equally many **distinct** outputs of residue $c^q$ with $v(y-[c]^q)\ge t$. The columns contain only zeros and ones and their sum of degrees is conserved. To check the valuation, group the subset by ratios that are roots of unity of $q$-power order. Different groups cannot meet during sorting. In one group take a reference $`z_0`$ and let $q^j$ be the largest order of a ratio to it. For $j=0$ there is just the output $`z_0^q`$. Otherwise every $q^j$-th root of unity differs from one by an element of valuation at least $t$, since this holds for a primitive one. Before step $j$ all the positions are in $`z_0^q\mu_{q^{j-1}}`$, where $`\mu_n`$ denotes the group of $n$-th roots of unity. That step moves distinct columns into disjoint cosets inside $`z_0^q\mu_{q^j}`$. Only column zero then remains, proving the assertion.

Let $e$ be the ramification index of $`\mathbb Q_q(x)`$ and let $\sigma$ in the decomposition group lift the residue Frobenius. We have $v(x-[\bar x])\ge1/e$ by Hensel lifting in this local field. Start with the inverse images under $\sigma$ of the inertia orbit of $x$. There are $e$ distinct roots by the inertia index formula. They belong to $G$, have the same positive absolute logarithmic Weil height, and satisfy the preceding assertion with $t=1/e$ and $c^q=\bar x$.

Retain the outputs outside $G$. Apply $\sigma^{-1}$ to all other outputs and use those distinct roots of $G$ as the next input subset. The same residue and precision conditions hold again. Each round multiplies the common height by $q$, as rotations and conjugations preserve height. Thus outputs of different rounds are distinct and the procedure stops since $G$ has only finitely many heights. Exactly $e$ outputs outside $G$ have been retained, each within valuation distance $v(x-y)\ge1/e$. This proves (3). There is no need for different input roots to use disjoint terminal sets, as each ordered pair contributes separately to a resultant.

## The common resultant at several multiplicities

Take $`m=\lfloor c_0 s^{-1/3}\rfloor`$, $M=\lfloor\epsilon m^2\rfloor$ and choose $M$ primes in $[Q,2Q]$ with

~~~math
                 Q=c_1 L/(sm),\qquad V=\lfloor A m X/L\rfloor .
~~~

Here $A$ is sufficiently large, $`c_1`$ sufficiently small that $`2Ac_1<1`$, and $`c_0`$ sufficiently small so that the interval contains at least $m^2$ primes by the prime number theorem. The fixed $\epsilon\in(0,1)$ will be chosen small. Write $\mathcal P$ for the selected primes, $`U=\mathop{\mathrm{lcm}}_{q\in\mathcal P}R_q`$, and $\langle\cdot\rangle$ for the average over embeddings of the common field.

We record why the following upper bound is uniform for integers $m\le j\le3m$. Put $`I_j=\gcd(G^j,U)`$ and
$`B_j=\mathop{\mathrm{Res}}(G^j/I_j,U/I_j)`$. Then

~~~math
            \mathop{\mathrm{deg}}\mathop{\mathrm{lcm}}(G^{3m},U)\le V,
             \qquad \langle\ln |B_j|\rangle\ll m^2X .                \tag{4}
~~~

Use the [common width argument](../2026-12-23/a-single-resultant-at-many-primes-and-the-entropy-of-the-heights.md#fitting-the-whole-least-common-multiple-at-one-width). The [sorted volume inequality](../2026-12-23/sorting-the-powered-layers-through-all-cyclotomic-orders.md#iterating-the-sorting-operation) gives $`\langle t_V(R_q)\rangle\le t_{qV}(G)\le X`$, and the [power bound (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) gives $`t_V(G^j)\le j^2(X+D/2)`$ since $V\le W$.

Starting from $G^{3m}$ adjoin the outputs by lcm. Stop if the nontorsion degree added first exceeds $V/2$. The overshoot is at most $D$, and the total torsion increase is at most $2MD/Q$ by the [cyclotomic calculation (2)](../2026-12-23/the-cyclotomic-part-after-sorting-prime-rotations.md#the-exact-excess). Thus this entire prefix fits at $V$ by (2) and the choice of $A$. For a step with current polynomial $P$ and $`J_q=\gcd(P,R_q)`$, let $`g_q`$ be the nontorsion degree added. The [single step deletion estimate (6)](../2026-12-23/the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#charging-only-new-roots-at-each-prime) gives a mean log resultant of $`P/J_q,R_q/J_q`$ at least $`\lfloor m/2\rfloor(g_q-2f/m)_+\ln q`$ since $G^m\mid P$. Sum the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at width $V$. The volume terms telescope, giving

~~~math
       m L\left(\sum g_q-2Mf/m\right)_+\ll m^2 X .
~~~

Consequently $`\sum g_q\ll mX/L`$ with an absolute constant independent of $A$, ruling out the stop. Now $`\langle t_V(U)\rangle\le MX`$ by the same lcm inequality since the extra nonzero integral resultants have nonnegative mean log modulus. Applying the inequality to $G^j,U$ proves (4).

For $q\in\mathcal P$ let $`\mathbb E_q`$ average valuations over places above $q$ with local degree weights normalized to sum to one. By the product formula for nonzero algebraic integers and $\ln q\asymp L$,

~~~math
        \sum_{q\in\mathcal P}\mathbb E_q v(B_j)\ll m^2X/L .           \tag{5}
~~~

## Controlling deletion on the input side

For each distinct nontorsion $x$ of $G$ put $`u_x=\mathop{\mathrm{mult}}_x U`$, using zero if absent. Define

~~~math
       l_x=\min\left\{1,\left(\frac{u_x}{m b_x}-1\right)_+\right\},
                \qquad T=\sum_x b_x^2 l_x^3 .
~~~

We will prove $T\ll X/(mL)$. At $j=3m$ the roots with $`l_x<1`$ still have at least $`m b_x`$ copies in $`G^j/I_j`$. The purpose of the intermediate values of $j$ is to control the others.

For each $y$ with $`l_y>0`$, choose one $q$ attaining $`u_y`$ in $`R_q`$ and one power of two $h$ with $`h\le u_y<2h`$. At a place above this $q$ use the [valuation matching (3)](../2026-12-23/the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#a-matching-at-every-place-above-the-prime) on the squarefree nontorsion input of multiplicities at least $h$. It is invariant under Galois and its sorted output is exactly the corresponding threshold of the nontorsion part of $`R_q`$. Use one such matching per $q,h$ and place. For each assigned $y$ keep its column $`c_{xy}`$ in that matching. These numbers satisfy

~~~math
 \begin{aligned}
       &0\le c_{xy}\le v(x-y),\qquad \sum_x c_{xy}=1,\qquad
         c_{xy}>0\ \Longrightarrow\ b_x\ge h\ge m b_y/2,
       \\ &\sum_{y\ {\rm assigned\ to}\ (q,h)} c_{xy}\le1 .
 \end{aligned}                                                        \tag{6}
~~~

Write $`\bar c_{xy}`$ for the place average of the column at its assigned prime. Only $y$ with $`l_y>0`$ are used in sums with these coefficients.

Take $m\le j\le2m$ and $\xi=j/m-1$. When $`l_x<\xi<l_y`$ the respective multiplicities in the first and second arguments of $`B_j`$ satisfy

~~~math
        j b_x-u_x\ge m b_x(\xi-l_x),\qquad
        u_y-j b_y\ge m b_y(l_y-\xi).
~~~

Thus for a column assigned to $q$ the pair $x,y$ contributes at least
$`\tfrac12 m^3 c_{xy} b_y^2(\xi-l_x)_+(l_y-\xi)_+`$
to $`v(B_j)`$. A diagonal pair never has the strict inequalities. There is no repeated charge for an ordered pair since each column uses just one bin at one prime.

Average over $j=m,\ldots,2m$. If $`\Delta=(l_y-l_x)_+\ge4/m`$, the middle half of the interval contains at least $m\Delta/4$ grid points and the product of the positive parts is at least $\Delta^2/16$ there. The smaller gaps cost at most $`64m^{-3}\sum_y b_y^2`$ in the following cubic sum. Hence (5), (6) and (2) yield

~~~math
       \sum_{x,y}\bar c_{xy} b_y^2(l_y-l_x)_+^3\ll X/(mL).           \tag{7}
~~~

The part involving $`l_x`$ itself is small by the row estimate in (6). Indeed $`b_y\le2h/m`$ and

~~~math
     \sum_{x,y}\bar c_{xy} b_y^2 l_x^3
        \le \frac{4M}{m^2}\sum_x l_x^3
                 \sum_{\substack{h\le b_x\\ h\ {\rm dyadic}}}h^2
        \le \frac{16M}{3m^2} T .
~~~

Use $`l_y^3\le4(l_y-l_x)_+^3+4l_x^3`$ and the unit column sums. Taking $\epsilon=1/100$ absorbs the last bound, proving $T\ll X/(mL)$.

Finally every output in (3) remains in $`U/I_{3m}`$, since it is outside $G$. For each selected prime and each place over it, (3) gives

~~~math
       v(B_{3m})\ge m\sum_{l_x<1} b_x\ge m(f-T).
~~~

Combining with (5) gives $f\le T+O(mX/(ML))\ll X/(mL)$. Since $m\asymp s^{-1/3}$ this is (1). No estimate on the number of heights, or on the lengths of the chains used for (3), enters the constant.
