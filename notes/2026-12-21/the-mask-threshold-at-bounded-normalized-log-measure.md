# The mask threshold at bounded normalized log measure

## Using the actual number of binary sums

Take strict degree records $P$ of degree $d$ with $H=\ln M(P)\to0$ and assume

~~~math
      H(\ln d/\ln\ln d)^3\le B,\qquad
      H_{\lfloor X\rfloor}\ge H/2,\qquad X=d\ln d ,
~~~

where $H_j$ is the minimum positive log measure through degree $j$ and $B$ is any fixed constant. The hypotheses are those of [the ordinary count at a record](linear-binary-averages-at-a-degree-record.md#a-finite-width-at-which-the-degree-term-survives) with the additional upper bound $B$. No convergence to $9/4$ is required.

Take any sufficiently large fixed $A$ depending only on $B$ and put $n=\lceil AX/H\rceil$. Let $x$ be a root of $P$ or a reduction at any $n$-bit prime. Write $Y$ for the number of ordinary binary subset sums of its first $n$ powers beginning with one. For the lattice cost on this list and the log volume excess of the coefficient shifts we prove

~~~math
 \boxed{\displaystyle
      C_t(n)=\min\{nt,\ln Y\}+o(X),\quad 0\le t\le\sqrt H,
      \qquad \ln Y=nH+E_P(n)+o(X).}                                  \tag{1}
~~~

Consequently for $q$ independent uniform masks and $N_k$ signed returns of weight $k$ under all masks, if $q\ln Y/n\to c\in(0,\infty)$, then for fixed $z>0$

~~~math
         \lim \frac1n\ln\mathbb E\sum_k z^k N_k
                              =\max(0,\ln(1+2z)-c).
~~~

The largest log fiber on binary words is $n(\ln 2-c)_++o(n)$ in probability. For $k/n\to u\ge 1-e^{-c}$ the limit of $n^{-1}\ln\mathbb E N_k$ equals $-u\ln u-(1-u)\ln(1-u)+u\ln2-c$, with the continuous endpoint convention. Indeed apply [the series and coefficient proof](the-binary-generating-function-at-the-lower-degree-bound.md#the-series-and-its-individual-coefficients) through (8), which needs only (1) and $q\asymp 1/H$. The correction $E_P(n)$ is of order $X$ by the record bounds. Using only $nH$ misses a fixed proportion of the cost at these widths.

## A positive fraction at every short width

Put $v=\sqrt H$, $L=\ln(1/H)$ and $U=H^{-1/3}$. We prove there is $\kappa=\kappa(B)>0$ such that for each sufficiently small fixed $\epsilon>0$,

~~~math
      C_v(w)-wH\ge\kappa X/2-o(X),\qquad w=\lfloor\epsilon n\rfloor . \tag{2}
~~~

The constant is independent of $A$. How small $\epsilon$ must be can depend on $A$. We have $\ln d\asymp_B UL$ by the upper hypothesis and the lower degree bound. We first show $C_v(w)\gg_B X$ with a constant independent of $\epsilon$ and $A$. We may assume $C_v(w)\le X$.

As in [the interval lattice calculation](linear-binary-averages-at-a-degree-record.md#a-common-cost-for-intervals-and-larger-masks), the costs agree at the prime and the algebraic root. By monotonicity the codimensions on the interval of widths $[w/2,w]$ are at most $X/v=o(w)$. They are nonincreasing by nesting and eventually equal at some consecutive widths $j,j+1$ there. Thus at $j$ a minimizing lattice is given by the first $m=j-k$ shifts of a polynomial $G$ of degree $k=o(w)$ divisible by $P$. Its ends are nonzero and it is monic up to sign with unit constant term since

~~~math
             H_G=\ln M(G)\le C_v(w)/m=O_{\epsilon,A}(H).
~~~

By the disjoint block estimate
$k\ln\lfloor j/k\rfloor\le 2C_v(w)$ and $j/k\gg_{\epsilon,A}1/\sqrt H$. In particular

~~~math
                        k\le 6 C_v(w)/L                              \tag{3}
~~~

eventually, with an absolute coefficient. Its optimizing density $g$ at $m$ in the [circle formula (7)](linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess) satisfies

~~~math
       \mathcal E(g)\le2C_v(w)+k,\qquad
       V*g\le V*\mu_G+\delta_G,\qquad
       \delta_G=O_{\epsilon,A}(H).
~~~

## Pairing with prime powers

Take $Y_0=U^2 L$ and all primes $r\in[Y_0,2Y_0]$, numbering $s\asymp U^2$ by the prime number theorem. Use [the Poisson densities](an-abel-sum-and-a-cutoff-below-the-degree.md#an-almost-constant-sum-of-positive-densities) $f_r$ at the powered polynomials $P_r$ with radial contraction $e^{-\lambda}$, $\lambda=H/d$. Each power has degree $d$ by the record property. Let $f=s^{-1}\sum_r f_r$. The diagonal and off-diagonal bounds (2) at that link give

~~~math
       \mathcal E(f)\ll X/s+dY_0H\ll_B dL/U.                         \tag{4}
~~~

Indeed $\ln(1/\lambda)=\ln d+L$, $L=o(\ln d)$, and $d^2\lambda=dH$.

For every selected prime, $P_r$ is coprime to $G$ eventually since its log measure $rH$ exceeds $H_G$. Further $P\mid G$ gives $`|\mathop{\mathrm{Res}}(G,P_r)|\ge r^d`$. Thus

~~~math
 \begin{aligned}
       \mathcal B(g,f_r)&\le \mathcal B(\mu_G,f_r)+d\delta_G
       \\ &\le d(H_G+\delta_G)+k rH+ kd\lambda-d\ln r .
 \end{aligned}
~~~

The contraction on just one side costs at most $\lambda$ per pair by $|1-tz|^2\ge t|1-z|^2$ for $|z|\le1$. The remaining terms are the folded resultant inequality. Since $\ln r\ge(2/3)L$ and $rH\le 2L/U$, averaging and using (3) gives

~~~math
      (2/3-o(1))dL\le 18 C_v(w)/U+|\mathcal B(g,f)|
             \le 18 C_v(w)/U+O_B\left(\sqrt{C_v(w)dL/U}\right).
~~~

After division by $dL$, the right hand side tends to zero if $C_v(w)/(dUL)$ tends to zero. More precisely it forces $C_v(w)\ge c_B X$ with a fixed $c_B>0$, because $\ln d\asymp_B UL$. This proves (2) by taking $\epsilon A<c_B/2$ and $\kappa\le c_B$.

Now choose $A>\max(8,2/\kappa)$. Apply [the averaging argument on translated intervals](averaging-the-active-positions-over-translated-intervals.md) using (2). This gives the first assertion of (1) with $nH+E_P(n)$ in place of $\ln Y$. The second assertion is the ordinary record calculation. The method requires $q$ of order $1/H$ for the stated generating function limit, so it still allows vanishing ordinary rates.

## Removing both record conditions

In fact (1) and the consequences stated above hold assuming only that $P$ is the minimal polynomial of a nontorsion algebraic unit, $d\to\infty$, and

~~~math
                   H(\ln d/\ln\ln d)^3\le B.
~~~

Here are all the changes, including those in the invoked averaging argument.

* The [degree bound for all units](a-radial-saving-in-the-powered-discriminant-bound.md) gives $\ln d\asymp_B UL$ and $H_{\lfloor X\rfloor}\ge bH$ for a fixed $0<b\le1/2$ depending only on $B$. Indeed for all sufficiently large degrees $j\le X$ the decreasing function $(\ln\ln j/\ln j)^3$ is at least its value at $X$, asymptotic to its value at $d$. Bounded degrees have a fixed positive minimum.
* Discard primes losing degree in the proof of (4). There are at most $\log_2 d=O_B(UL)=o(U^2)$ by [successive powering](the-binary-generating-function-at-the-lower-degree-bound.md#dropping-the-degree-record-hypothesis). The retained primes give the same bounds. Thus (2) holds unchanged. The lower estimate $E_P(n)\gg_B X$ used in interpreting (1) follows at once from (2) and the trial by the shifts of $P$ on that shorter interval.
* In [the interval where the excess reaches its final value](averaging-the-active-positions-over-translated-intervals.md#the-interval-where-the-excess-reaches-its-final-value), use length $\lceil X/(bH)\rceil$ in place of $\lceil2X/H\rceil$. In the last quarter of this interval the same proof gives $k=o(X)$. Any additional nontorsion factor then has log measure at least $bH$, so its cost alone would be at least $(3/4-o(1))X$ in excess of the linear term, impossible since $E_P(n)\le X/2+o(X)$. For the remaining cyclotomic factors use the [pairing argument](linear-binary-averages-at-a-degree-record.md#removing-the-cyclotomic-part-at-the-required-scale) with the primes in $[H^{-1/2},2H^{-1/2}]$ that preserve degree. The count is $\gg U^{3/2}/L$ after deleting $O_B(UL)$ primes. The bounds $\ln q=O(L)$ and $qH=o(1)$ suffice there.
* Take $A>\max(8,2/(b\kappa))$ in the rest of the averaging argument. The new interval length divided by $n$ is still strictly below $\kappa$ eventually. The remaining estimates use only the plateau on this interval, the extreme increments, the divisibility of the minimizing lattices and (2), all proved under the stated bound on $B$. This gives $C_t(n)=\min(nt,nH+E_P(n))+o(X)$. The [ordinary peak and projected cube estimates](linear-binary-averages-at-a-degree-record.md#returning-to-the-two-finite-counts) at threshold $\sqrt H$ give the formula for $\ln Y$.

The condition on $B$ still permits log measure tending to zero. A hypothetical sequence with a vanishing measure could also have unbounded $H(\ln d/\ln\ln d)^3$.
