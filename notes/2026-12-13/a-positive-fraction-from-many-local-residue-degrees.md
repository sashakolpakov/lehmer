# A positive fraction from many local residue degrees

Let $\alpha$ be a nontorsion algebraic unit, $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, and $H=\ln M(\alpha)$. Fix $C\ge1$, $0<\epsilon\le1$, and $0<\eta\le1$. At any rational prime $\ell$ choose an integer $F\ge1$ such that $\ell^F\le Cd$. For a place $v\mid\ell$ write $e_v$ for its ramification index, $f_v$ for its residue field degree, and $g_v$ for the degree over $\mathbb F_\ell$ of the residue of $\alpha$. Count a place when

```math
  g_v\le F,\qquad e_v\le \ell^{\lfloor(1-\epsilon)(F-g_v)\rfloor}.
```

If the counted places have total local degree $\sum_v e_v f_v\ge\eta d$, then

```math
 H\ge h_0:=\frac1C\left(\frac{\eta\ln 2}{4}
                      (1-2^{-\epsilon/3})\right)^3>0.                 \tag{1}
```

The same constant works for every prime, degree, and distribution of the counted places. In particular, the criterion includes every unramified place with $g_v\le F$. If these unramified places carry half the degree and $\ell^F\le d$, the sharper estimate below retains at least **one position per 2,000**. Several places can give the same irreducible factor of the reduction of the minimal polynomial. Each contributes its full local degree, even when $\ell$ divides the index of $\mathbb Z[\alpha]$ in the maximal order.

## A bound for one exponent

Let $\delta_m=d^{-1}\sum_v e_v f_v$, summed over the places where $\alpha^m-1\in\ell O_{K_v}$. For every $J\ge2$ the Vandermonde polynomial $V_J(X)=\prod_{i=1}^{J-1}(1-X^i)^{J-i}$ has degree $J(J^2-1)/6$ and modulus at most $J^{J/2}$ on the unit circle by Hadamard's inequality. The maximum modulus principle applied to the polynomial and its reversal bounds its modulus at $z$ by $J^{J/2}\max(1,|z|)^{\deg V_J}$. At each counted place every $1-\alpha^{mi}$ belongs to $\ell O_{K_v}$. The absolute norm of $V_J(\alpha^m)$ is a positive integer, since $\alpha$ is nontorsion. The local divisibility and the complex bound give

```math
 \delta_m\ln\ell\le\frac{\ln J}{J-1}+\frac{J+1}{3}\,x,
 \qquad x=\frac{mH}{d}.
```

For $0<x\le1$ take $J=1+\lceil x^{-1/2}\rceil$. The right side is at most $`\sqrt x\,(\ln3+4/3+\tfrac12\ln(1/x))\le4x^{1/3}`$. The last step uses $x^{1/6}\ln(1/x)\le6/\mathrm e$. For $x>1$ use $\delta_m\le1$. Together these give $\delta_m\le (4/\ln2)x^{1/3}$ at every exponent. [Ramification-weighted Vandermonde bound](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md)

## Summing over the residue degrees

Group the counted places by $g=g_v$, put $j=F-g$, and take $q_j=\ell^{\lfloor(1-\epsilon)j\rfloor}$ and $m_j=q_j(\ell^g-1)$. The residue of $\alpha^{\ell^g-1}$ equals one. Write $\alpha^{\ell^g-1}=1+u$ with $u$ in the local maximal ideal. Since $q_j\ge e_v$, one has $u^{q_j}\in\ell O_{K_v}$. In the characteristic-$`\ell`$ ring $O_{K_v}/\ell O_{K_v}$ the $q_j$-th power sends $1+u$ to $1+u^{q_j}$, giving $\alpha^{m_j}-1\in\ell O_{K_v}$. This proves the required divisibility in the presence of ramification.

Now $m_j/d\le C\ell^{-\epsilon j}\le C2^{-\epsilon j}$. Thus the total normalized local degree in stratum $j$ is at most $(4/\ln2)(CH)^{1/3}2^{-\epsilon j/3}$. Summing the geometric series gives (1).

At every width $a$, at least $2a/(5\lceil\ln3/h_0\rceil)$ positions of the powers of $\alpha$ have distinct binary subset sums. When $\alpha$ is a marked collision root for the finite prime input, the same fraction applies on its original list. The unresolved case permits the counted local degree to be arbitrarily small at every eligible prime. [All-width extraction and finite-prime transfer](a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

## Half the degree at unramified places

Take $C=\epsilon=1$ and $\eta=1/2$. Then $m_j/d\le2^{-j}$. In the bound for one exponent choose $J_j=1+\lceil100\cdot2^{j/2}\rceil$ separately at each $j$ and put $u=2^{-1/2}$. Since $J_j\le102\cdot2^{j/2}$ and $J_j-1\ge100\cdot2^{j/2}$, summing the constant terms gives

```math
 \sum_{j\ge0}\frac{\ln J_j}{J_j-1}
 \le\frac{1}{100}\left(\frac{\ln102}{1-u}+\frac{(\ln2)u}{2(1-u)^2}\right)<0.1866.
```

The coefficient of $H$ in the sum is at most $\sum_{j\ge0}(100\cdot2^{j/2}+3)2^{-j}/3=(100/(1-u)+6)/3<116$. The counted strata are disjoint and have normalized weight at least one half. Hence $(\ln2)/2<0.1866+116H$, giving $H>((\ln2)/2-0.1866)/116>\ln(3)/800$. The extraction bound with $\lceil\ln(3)/H\rceil\le800$ yields the claimed fraction $1/2000$ on the original positions.
