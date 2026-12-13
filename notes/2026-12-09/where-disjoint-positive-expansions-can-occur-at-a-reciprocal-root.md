# Where disjoint positive expansions can occur at a reciprocal root

Suppose $r\ge2$ disjoint nonempty subsets of nonnegative integer sites have equal polynomial sums at a real $\beta>1$. First suppose the same subsets give equal sums at $\beta^{-1}$ as well. This holds in particular for a Salem number. Translating all the sites preserves both equalities. We give a stronger feasible interval for rows of three sites, an exclusion near algebraic references at arbitrary row sizes, and a width bound from reductions modulo rational primes. The size of the individual rows is not bounded in the definition of the packing number. [Disjoint representations and the positive-real upper bound](how-many-disjoint-positive-representations-can-share-one-value.md)

## The order of seven disjoint triples

If all rows are triples, then for every $1\le i<r$,
$$
                  \beta^{4i-3}(\beta^{r-i}-1)<1.                          \tag{1}
$$
In particular seven such triples require $\beta$ to be below the unique root greater than one of $T^{13}(T^3-1)=1$, approximately $1.094229586$. The upper bound from the real embedding alone for arbitrary finite row size is $7/6$. Along any family with $r\to\infty$, (1) gives $\limsup r\ln\beta\le\tfrac14\ln(256/27)=0.562335\ldots$.

Write row $i$ as $l_i<m_i<u_i$, with the row labels in increasing order of $l_i$. For two rows $i<j$, let $W$ be the first indicator polynomial minus the second. The coefficients of $W/(1-T)$ are the successive partial sums of its six nonzero signs, repeated between occupied sites. Since this quotient vanishes at $\beta$ and $\beta^{-1}$, Descartes' rule requires at least two sign changes after zeros are removed. The bridge of six unit steps starts positive and ends at zero. To go successively from $0$ to $1,-1,1,0$ already uses six steps, so the only possible signs are $+,-,-,+,+,-$. Consequently
$$
                  l_i<l_j<m_j<m_i<u_i<u_j .
$$
The quotient equals the indicator of $[l_i,l_j)$ minus that of $[m_j,m_i)$ plus that of $[u_i,u_j)$, referring to integer sites. Put $a=l_j-l_i$, $b=m_i-m_j$, $c=u_j-u_i$. For a set $A$ of exponents its two evaluations have product
$$
     \left(\sum_{e\in A}\beta^e\right)\left(\sum_{e\in A}\beta^{-e}\right)
       =|A|+2\sum_{e<f\,\in A}\cosh((f-e)\ln\beta).
$$
For the union of the two outer intervals this product strictly exceeds the product for a consecutive interval of length $a+c$. Making those two intervals adjacent preserves internal distances and strictly decreases every cross-distance. Their actual product equals that of the consecutive middle interval, of length $b$. The interval product increases strictly with its length. Thus $b\ge a+c+1$. In particular the successive middle exponents decrease by at least three, and the outer exponents each increase by at least one. For $i<r$ the equality at $\beta$ gives
$$
 \beta^{u_i}(\beta^{r-i}-1)\le \beta^{u_r}-\beta^{u_i}<\beta^{m_i},
 \qquad u_i-m_i\ge4i-3 .
$$
This proves (1). For the asymptotic bound, $i=1$ first bounds $r\ln\beta$. At any subsequential limit $x$ of this quantity, $e^{4tx}(e^{(1-t)x}-1)\le1$ for $0\le t\le1$. If $x\ge\ln(4/3)$, take $t=1-\ln(4/3)/x$; smaller $x$ already satisfy the assertion. No pair of disjoint one- or two-site equal-cardinality rows is possible under the same two real equalities, since a four-step bridge can have at most one sign change.

## How many sites are needed near an algebraic reference

Fix a real algebraic $\lambda>1$. Suppose at most $s<r$ disjoint positive representations can share a value at $\lambda$, allowing arbitrary finite cardinalities. This is the same supremum as with equal cardinalities by cyclically concatenating translated copies of the rows. The cap also holds at $q_0=\lambda^{-1}$ by reflecting all the exponents. Let $k$ be the largest row size in a proposed reciprocal $r$-row family at $\beta$, and $K$ its total number of occupied sites. Put
$$
 H_0=\ln M(\lambda),\quad h_0=\ln\lambda,\quad
 B=H_0/h_0\ge1,\quad
 v_0=\#\{\text{conjugates of }\lambda\text{ of modulus one}\}.
$$
All constants below depend only on the fixed $\lambda$. Uniformly over the degree of $\beta$ and the span of the sites, if $\beta$ lies sufficiently close to $\lambda$ and $B=1$, then
$$
 \ln(1/|\beta-\lambda|)
 \ll_\lambda \left(1+\frac{K}{2(r-s)}\right)(1+v_0\ln(2k)).              \tag{2}
$$
When $B>1$ one has
$$
 \ln\ln(1/|\beta-\lambda|)
 \le \frac{K-2r}{2(r-s)}\ln B+\ln(1+v_0\ln(2k))+O_\lambda(1).           \tag{3}
$$
There are no one-site families at any such $\beta$; all rows in the arguments below meet two disjoint end windows whenever the full span is long. In (3) for general unequal rows with $K<2r$ the right side can instead use $(K-2r)_+$.

Here is a finite proof of the exclusions. A nonzero signed difference $V$ of two prefixes of these rows, of degree at most $m$, either vanishes at $q_0$ or obeys
$$
 |V(q_0)|\ge g(m)=c_\lambda(2k)^{-v_0}e^{-H_0m},\qquad 0<c_\lambda\le1.    \tag{4}
$$
Use the nonzero integer resultant with the primitive minimal polynomial of $q_0$. At conjugates inside the disk the geometric sum is bounded by a fixed constant, outside it by a constant times their modulus to the $m$th power, and on its boundary by $2k$. Including the leading coefficient gives precisely $M(q_0)^m=M(\lambda)^m$. The same bound applies to complete rows of span at most $m$.

Take $q=\beta^{-1}$ sufficiently close to $q_0$ that $q\le q_+=(1+q_0)/2$. Any signed polynomial of coefficient moduli at most one changes by at most $C|q-q_0|$ between $q$ and $q_0$, with $C=(1-q_+)^{-2}$. Translate the occupied span to $[0,M]$. Both the original rows and their reflections about $M/2$ agree at $q$. In each orientation the common sum is at least one since some row uses site zero. Thus all rows meet $[0,m_0]$ for a fixed $m_0$ with $q_+^{m_0+1}/(1-q_+)<1$. Define
$$
 m_{t+1}=\max\!\left(m_t+1,\left\lceil Bm_t+
    \frac{v_0\ln(2k)+\ln[8/(c_\lambda(1-q_0))]}{h_0}\right\rceil\right).
$$
Then $2q_0^{m_{t+1}+1}/(1-q_0)<g(m_t)/4$.

For an integer $J\ge1$ with $|q-q_0|<g(2m_J)/(4C)$, one must have
$$
                        K\ge2r+2(r-s)J.                                    \tag{5}
$$
If $M\le2m_J$, each pair of complete rows differs at $q_0$ by less than $g(2m_J)$. By (4) all agree there, contradicting the cap $s$. Otherwise the two end windows of length $m_J+1$ are disjoint. At either end consider rows having no site in $(m_t,m_{t+1}]$. Their nonempty prefixes through $m_t$ differ at $q_0$ by at most the full difference $C|q-q_0|$ plus their two tails beyond $m_{t+1}$, less than $g(m_t)$. They all agree at $q_0$, and so there are at most $s$ such rows. This charges at least $r-s$ new sites to this interval besides the initial $r$ sites at that end. Summing at both ends proves (5).

Choose $J=\max(1,\lfloor(K-2r)/(2(r-s))\rfloor+1)$. The case $K<2r$ uses the positive-part convention above. The strict reverse of (5) forces $|q-q_0|\ge g(2m_J)/(4C)$. Iterating the displayed recurrence gives $m_J\ll_\lambda(1+J)(1+v_0\ln(2k))$ when $B=1$, and $m_J\ll_\lambda B^J(1+v_0\ln(2k))$ when $B>1$. Near $\lambda$, $|q-q_0|$ and $|\beta-\lambda|$ differ by bounded factors, proving (2)–(3). The second end in (5) uses the equality at the reciprocal input on the same rows.

For instance let $\lambda$ be a positive full-degree $b$th radical of Lehmer's Salem number, for fixed $b\ge2$. There are infinitely many such $b$. Then $\lambda<7/6$, $R(\lambda)=6$ and $B=b$. For seven disjoint equal $k$-site representations at any reciprocal $\beta\to\lambda$, (3) gives
$$
            k\ge\left(\frac{2}{7\ln b}-o_b(1)\right)
                        \ln\ln(1/|\beta-\lambda|).
$$
Thus each fixed row size has an excluded neighborhood centered strictly inside the real-cover interval for seven. This conclusion permits the row size to diverge as the source approaches the reference. [Packing under radicals and the six representations at Lehmer's number](how-many-disjoint-positive-representations-can-share-one-value.md#behavior-under-radicals)

## A prime-power test for short occupied spans

For $r$ equal $k$-site rows at a Salem number of degree $d$, let $H=\ln\beta$ and $M$ be their exponent span. For each rational prime $\ell$ with $\ell H\ge h_r=\ln(r/(r-1))$,
$$
                    \frac Md\ge \frac{\ln(\ell/(2k))}{\ell H}.            \tag{6}
$$
At $\beta^\ell$ at least two rows have different sums, since $r$ disjoint equal representations would violate the strict cover $R(\beta^\ell)<\beta^\ell/(\beta^\ell-1)\le r$. Their nonzero difference $V(\beta^\ell)$ belongs to $\ell\mathbb Z[\beta]$, by the characteristic-$\ell$ identity $V(\beta^\ell)\equiv V(\beta)^\ell$. Its norm is a nonzero multiple of $\ell^d$. The embedding bounds at the expanding and contracting real places and the other $d-2$ unit-circle places give $|N(V(\beta^\ell))|\le (2k)^d e^{M\ell H}$. This proves (6). In particular if $rkH$ is sufficiently small, Bertrand's postulate supplies $\ell\in[h_r/H,2h_r/H]$, and $M/d\gg r\ln(1/(rkH))$. The bound concerns the original finite exponent span.
