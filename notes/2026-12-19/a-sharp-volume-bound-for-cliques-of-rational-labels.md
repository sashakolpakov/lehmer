# A sharp volume bound for cliques of rational labels

The [single missing residue graph](a-single-missing-binary-residue-and-the-number-of-colors.md#the-graph-and-a-sufficient-bound) needs cliques of size asymptotic to $\kappa$ if uniform exponential growth fails. We give a structural restriction above $(3/\pi+o(1))\kappa$. Nearly all the vertices must then come from short lists of powers or short lists of roots of a common element. The fraction $3/\pi=0.954929\ldots$ is sharp for the rational label argument.

## An arithmetic theorem

For $x,y$ positive rationals let $L(x,y)$ be the sum of the numerator and denominator of $x/y$ in lowest terms. Let $\mathcal A$ be a nonempty set of distinct positive rationals with

~~~math
                 L(x,y)\le K\qquad(x,y\in\mathcal A),\qquad K\ge 2.       \tag{1}
~~~

All asymptotics are for $K\to\infty$. The set is finite by comparison with any one member. For each prime $\ell$ take the lower median $m_\ell$ of $v_\ell(x)$ on the set, and put

~~~math
          c=\prod_\ell \ell^{m_\ell},\qquad
          x/c=a_x/b_x,\qquad \gcd(a_x,b_x)=1.
~~~

Use positive integers in these fractions. Let $R$ be the lower median of $x/c$, and define

~~~math
                A=\sqrt{KR},\qquad B=\sqrt{K/R}.
~~~

**Theorem.** If $\min(A,B)\to\infty$, then

~~~math
                 \boxed{\displaystyle
                    |\mathcal A|\le \left(\frac{3}{2\pi}+o(1)\right)K.}   \tag{2}
~~~

The constant is attained asymptotically. For every fixed $\sigma>3/(2\pi)$ there is a constant $C_\sigma$ such that $|\mathcal A|\ge\sigma K$ forces $\min(A,B)\le C_\sigma$. For every $\epsilon>0$ there is then a positive rational $q$ and one choice of sign such that

~~~math
        x=q\,i_x^{\pm1},\qquad i_x\in\mathbb Z,\quad
          1\le i_x\le C_{\sigma,\epsilon} K                           \tag{3}
~~~

for at least $(1-\epsilon)|\mathcal A|$ labels. One sign works throughout this subset.

For comparison, (1) alone gives $|\mathcal A|\le (1/2+o(1))K$ by reducing the ratios to one label modulo the first prime above $K$ and identifying opposite residues. Distinct labels have distinct classes by (1). The integers through $K/2$ show sharpness there.

## Concentration after taking medians

We show that whenever $|\mathcal A|\ge\delta K$ for fixed $\delta>0$, the points

~~~math
               (a_x/A,b_x/B)                                          \tag{4}
~~~

lie in a fixed compact rectangle inside the positive quadrant apart from an arbitrarily small fraction. The rectangle depends only on $\delta$ and that fraction.

We use [Green and Walker, Theorem 1.1](https://arxiv.org/pdf/2012.02078#page=1) in the complete bipartite case. Two sets of integers in $[X,2X]$ and $[Y,2Y]$ with every cross gcd greater than $D$ have product of sizes $O(XY/D^2)$ for $1\le D\le\min(X,Y)$. We may clear denominators and enlarge a common integer scaling whenever needed. If we know a lower bound $D_0$ on the cross gcds and both sets are nonempty, then $D_0\le 2\min(X,Y)$, so taking $D=D_0/4$ suffices after scaling.

Put $M_i$ equal to the number with $2^i\le x/c<2^{i+1}$. Clearing denominators, the gcd on a pair of bands is at least the larger of their two lower endpoints divided by $K$, by (1). Hence

~~~math
                   M_i M_h\ll K^2 2^{-|i-h|}.                         \tag{5}
~~~

If the largest band has size $uK$, summing the smaller of $uK$ and the bound from (5) against that band gives $|\mathcal A|\ll uK(1+\ln^+(1/u))$. Hence $u\gg_\delta1$. By (5) the tails decay geometrically away from this band. The median lies within a bounded number of bands of it. Writing $i_0=\lfloor\log_2 R\rfloor$ gives $M_i\ll_\delta K2^{-|i-i_0|}$.

For uniform $x$ in the set and $t\ge1$ we have

~~~math
       \Pr(\ell^t\mid a_x)+\Pr(\ell^t\mid b_x)\ll_\delta \ell^{-t}.      \tag{6}
~~~

Indeed at least half the labels have $v_\ell(x/c)\le0$. Some band within $O_\delta(1)$ of $i_0$ contains $\gg_\delta K$ such labels. Compare them with the labels in band $i$ with $v_\ell(x/c)\ge t$. Divide the latter by $\ell^t$ after clearing denominators. The gcd across the two sets is unchanged since the valuation on the divided side is still at least that on the other. Thus the numerator $XY$ in the Green–Walker bound acquires a factor $\ell^{-t}$ while the gcd lower bound stays the same. This gives $O_\delta(K2^{-|i-i_0|}\ell^{-t})$ for the number in question. Sum over $i$. For the other sign use reciprocals, for which zero is still a median of every centered valuation.

Write $T_x=a_x b_x$. For independent uniform labels $x,y$ put $G(x,y)=\gcd(a_x,a_y)\gcd(b_x,b_y)$. This is exactly the gcd cancelled in the ratio. By (6),

~~~math
         \mathbb E\ln G(x,y)\ll_\delta
             \sum_{\ell\ {\rm prime}}\sum_{t\ge1}\ell^{-2t}\ln\ell
             \ll 1
~~~

with the constant in the first inequality allowed to depend on $\delta$. Since $2\sqrt{T_xT_y}\le KG(x,y)$ we get $\mathbb E\ln(T_x/K)\le O_\delta(1)$. To control the negative part, in band $i$ the condition $T_x\le K e^{-s}$ gives

~~~math
          a_x\le\sqrt{2^{i+1}K e^{-s}},\qquad
          b_x\le\sqrt{2^{-i}K e^{-s}}.
~~~

There are at most $\sqrt2 K e^{-s}$ integer pairs there. Summing the minimum of this and the geometric bound on $M_i$ gives $\Pr(T_x\le Ke^{-s})\ll_\delta (1+s)e^{-s}$ for $s\ge0$. Integration bounds the mean negative part. Consequently

~~~math
          \mathbb E|\ln(T_x/K)|+\mathbb E|\ln((x/c)/R)|\ll_\delta1.    \tag{7}
~~~

The sum and difference of those two logarithms before taking absolute values give twice the log coordinates in (4). This proves the asserted concentration.

## A volume inequality with the prime factors included

Fix a finite set of primes $\mathcal P$. For $v\in\mathbb Z^{\mathcal P}$ write

~~~math
        \lambda(v)=\sum_{\ell\in\mathcal P}|v_\ell|\ln\ell,\qquad
        g(v,w)=\exp\left(\frac{\lambda(v)+\lambda(w)-\lambda(v-w)}2\right).
~~~

For a pair of reduced fractions with valuation vectors $v,w$, this $g$ is precisely the part of $G$ supported on $\mathcal P$.

Let $E_v$ be finite unions of compact rectangles in the open positive quadrant, only finitely many nonempty. Suppose for every $v,w$ and points $(s,t)\in E_v$, $(s',t')\in E_w$ we have

~~~math
                       st'+s't\le C g(v,w).                           \tag{8}
~~~

We claim the following bound, where area is ordinary plane area.

~~~math
    \sum_v e^{-\lambda(v)}\mathop{\mathrm{area}}(E_v)
             \le \frac{\pi C}{4}\prod_{\ell\in\mathcal P}
                                     \frac{\ell+1}{\ell-1}.            \tag{9}
~~~

Use $s=\sqrt T e^u$, $t=\sqrt T e^{-u}$. The absolute Jacobian in $T,u$ is one. Write $R_v(u)$ for the largest $T$ in the section, zero for an empty section, so $`\mathop{\mathrm{area}}(E_v)\le\int R_v`$. Define

~~~math
        Z_v(u)= e^{-\lambda(v)}R_v(u),\qquad
        F_v(u)=\frac{C e^{-\lambda(v)}}{2\cosh(2u)}.
~~~

As $st'+s't=2\sqrt{TT'}\cosh(u-u')$, (8) gives

~~~math
   Z_v(u)Z_w(u')\le
       \frac{C^2 e^{-\lambda(v-w)}}{4\cosh^2(u-u')}
       = F_{\lfloor(v-w)/2\rfloor}((u-u')/2)
         F_{\lceil(v-w)/2\rceil}((u-u')/2).                           \tag{10}
~~~

The last equality uses coordinatewise rounding. The absolute values of the two rounded halves of any integer add to its absolute value.

Apply the [continuous and discrete Prékopa–Leindler inequalities, Theorems 1 and 3](https://tetali.math.gatech.edu/PUBLIS/PL-Transp-GRST.pdf) to (10) after reflecting the second input $(w,u')$. Explicitly, the continuous inequality with the geometric mean of the two functions on the right, then Cauchy–Schwarz, bounds the product of the two input integrals by the product of the two output integrals. Now apply the Klartag–Lehec discrete inequality in one coordinate at a time. In each application the hypothesis is $f(i)g(j)\le h(\lfloor(i+j)/2\rfloor)k(\lceil(i+j)/2\rceil)$, and the conclusion bounds the product of the two input sums by the product of the two output sums. All these sums converge. We obtain

~~~math
               \sum_v\int Z_v \le \sum_v\int F_v
                  = \frac{\pi C}{4}\prod_{\ell\in\mathcal P}
                                      \frac{\ell+1}{\ell-1}.
~~~

This proves (9).

## Passing from fractions to area

It suffices to treat $|\mathcal A|\ge\delta K$ and $\min(A,B)\to\infty$. Fix a rectangle $J=[h,H]^2$ with $0<h<H$ containing (4) up to a fraction $\epsilon$ as in (7). Partition $J$ into finitely many axis-parallel boxes so each coordinate varies by a factor at most $1+\eta$ on a box. Assign boundary points to just one box.

Take $\mathcal P$ to be all primes through $P\ge2$. First fix $P$ and an integer cutoff $m$. In each box $I$ count **all** positive pairs $(a,b)$ with $(a/A,b/B)\in I$, with no simultaneous divisibility by any prime in $\mathcal P$ and with prescribed valuations $v_\ell(a/b)=v_\ell$, $|v_\ell|\le m$, for $\ell\in\mathcal P$. These conditions prescribe residue classes modulo a fixed integer. Their count divided by $K=AB$ tends to

~~~math
             \mathop{\mathrm{area}}(I)e^{-\lambda(v)}
                          \prod_{\ell\le P}(1-1/\ell)^2,               \tag{11}
~~~

where products indexed by $\ell$ are over primes. Indeed at each prime one valuation must be zero and the other is prescribed. Labels omitted by the cutoff inside $J$ number at most $2H^2 K\sum_{\ell\le P}\ell^{-m-1}$ by counting multiples.

For each box and vector keep the cell if at least a fraction $\tau=P^{-1/4}$ of the counted pairs are labels of $\mathcal A$. The discarded cells cost at most $\tau H^2 K$ labels. Let $E_v$ be the union of the closures of retained boxes for $v$.

**Pair selection.** In any two retained cells, including the same cell twice, there are two labels for which $G$ has no prime divisor above $P$, provided $P$ and then $K$ are sufficiently large. To see this, take independent uniform pairs from the two full cells used in (11). For fixed prime $\ell>P$ the chance that the two first coordinates are both divisible by $\ell$ tends to $\ell^{-2}$ by the Chinese remainder theorem, and likewise for the two second coordinates. These bounds can be summed in the limit. In fact, for fixed cells the probability of divisibility in one first coordinate is at most $O_{I,v,P,m,J}(1/\ell)$, by the bound $\lfloor HA/\ell\rfloor HB$ and the positive limit in (11). The same holds in the second coordinate. Independence gives a summable majorant, even if $A$ and $B$ grow at very different speeds. Thus the limiting upper bound on the bad probability is $2\sum_{\ell>P}\ell^{-2}\le 2/\lfloor P\rfloor$, below $\tau^2$ for large $P$. There are finitely many cells at this stage, and the probability of selecting two labels is at least $\tau^2$. This proves the selection.

For the selected labels (1) divided through by $K$ gives (8) with $C=1$. Moving to arbitrary points of the same two boxes costs at most the factor $C=(1+\eta)^2$. Now (9) and (11) give

~~~math
 \limsup_{K\to\infty}\frac{(1-\epsilon)|\mathcal A|}{K}
    \le \frac{\pi(1+\eta)^2}{4}\prod_{\ell\le P}(1-\ell^{-2})
        + H^2\left(P^{-1/4}+2\sum_{\ell\le P}\ell^{-m-1}\right).        \tag{12}
~~~

The counting errors are uniform over the finitely many choices of retained cells. Let $m$ and then $P$ tend to infinity with the rectangle fixed. Finally let $\eta,\epsilon$ decrease to zero. The product tends to $6/\pi^2$, proving (2).

For equality to leading order take all reduced fractions $a/b$ with $a,b>0$ and $a^2+b^2\le K$. Cauchy–Schwarz gives (1) even before cancelling common factors. Counting primitive lattice points in the quarter disk gives $(\pi/4)K/\zeta(2)+O(\sqrt K\ln K)$ by Möbius inversion. The set is symmetric under inversion. Every prime has strictly fewer than half the fractions with positive valuation, and likewise with negative valuation, since $1$ occurs. Thus $c=R=1$ and both scales tend to infinity.

## The surviving lists

The bound on $\min(A,B)$ above the threshold follows by contradiction from (2). For $B$ bounded, (7) gives $b_x\le C$ and $a_x\le C K$ on the required fraction for some fixed $C$ depending only on $\sigma,\epsilon$. Here $B$ is bounded below as well since the integer $b_x$ is positive and $b_x/B$ is bounded on this fraction. Multiplying all these fractions by the least common multiple of the positive integers through $C$ proves (3). For bounded $A$ apply the same argument to the reciprocals.

## Consequence for mixed binary arrays

Use the [component and degree theorem](a-common-root-and-the-degree-cost-of-a-clique-missing-one-target.md#statements) at its nonexceptional widths under failure of uniform growth. In any clique let $\mathcal A$ be the distinct lift degrees $d_x$. Each occurs at most twice, and (1) holds with $K=(1+o(1))\kappa$ by the edge inequality. Thus if both median scales grow, the clique has at most

~~~math
                     (3/\pi+o(1))\kappa
~~~

vertices. This conclusion concerns the actual degrees. Sharpness of the arithmetic constant alone does not produce such cliques in the field.

Fix $\gamma>3/\pi$ and $\epsilon>0$. In any clique of size at least $\gamma\kappa$, all but an $\epsilon$ fraction of its vertices can be inverted individually to form one of the following two lists in a single cyclic subgroup, with indices at most $C_{\gamma,\epsilon}\kappa$.

* They are roots of one element $y$, with $z_x^{i_x}=y$.
* They are powers of one element $y$, with $z_x=y^{i_x}$.

Indeed apply (3) to the degrees, with the discarded fraction halved to allow for multiplicities. The oriented elements in the component theorem have $z_x^{d_x/g}=z$ for $g$ the gcd of the selected degrees. If $d_x=q i_x$, their reduced indices are $i_x/\gcd i_x$, giving the first alternative after raising $z$ to that gcd. If $d_x=q/i_x$, their reduced indices are $U/i_x$ with $U$ the least common multiple of the selected indices. Take the unique $U$-th root of $z$ in the subgroup to get the second alternative. The indices are $O_{\gamma,\epsilon}(\kappa)\ll_{\gamma,\epsilon} j^3$, so their prime divisors are excluded from the subgroup order.

This leaves the one-dimensional lists, including the roots in the original construction. It does not yet imply uniform exponential growth.
