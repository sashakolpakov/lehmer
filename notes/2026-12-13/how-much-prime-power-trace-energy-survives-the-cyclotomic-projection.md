# How much prime-power trace energy survives the cyclotomic projection?

Section 20 of *Weighted subset sums of powers in a prime cyclic group*, version 3, compares a collision polynomial with 21 of its prime powers. Letting the prime interval and the smoothing radius vary gives a necessary lower bound that tends to infinity. It applies to the actual conjugates after the root-of-unity quotients have been removed.

Let $g$ be a monic irreducible polynomial of a nontorsion algebraic unit. Suppose no two distinct roots have a root of unity as their quotient. Put $d=\deg g$, $\tau=\ln M(g)$, and work along any sequence with $\tau\to0$. In particular $d\to\infty$. Define
```math
 Y=\tau^{-2/3}\ln(1/\tau),\quad s=Y\tau,\quad r=e^{-s/d},\quad
 \mathcal L=\{\ell\text{ prime}:Y\le\ell\le 2Y\},\quad q=|\mathcal L|.
```
For roots $\alpha_i$ let $z_i=\alpha_i/\max(1,|\alpha_i|)^2$. The real vector $v_k$ has coordinates $\sqrt{r^n/n}\sum_i z_i^{kn}$ for $n\ge1$. For each $m$ use the same vector construction on all primitive $`m`$th roots of unity, at power one, and call the vector $u_m$. Let $Q$ project orthogonally off the span of all $u_m$ for
```math
                  m\le H=\left\lfloor\sqrt{d/\ln d}\right\rfloor .
```
Then for some absolute $c>0$, eventually
```math
 \frac{1}{d}\left(\|Qv_1\|^2+
       \frac1q\sum_{\ell\in\mathcal L}\|Qv_\ell\|^2\right)
       \ge c\,\tau^{-1/3}\ln(1/\tau).                              \tag{1}
```
Thus the growing energy must survive the removal of all these cyclotomic directions. An upper bound of smaller order for this same average on every putative sequence would settle the uniform-fraction question. An upper bound of that strength is open. For the unprojected discriminant, Matveev's theorem already gives the same order of growth for $`\ln(d/|\mathop{\mathrm{disc}}g|^{1/d})`$. [Matveev's theorem and its degree hypothesis](https://www.mathnet.ru/eng/mzm1729)

## Pairings from integer resultants

The roots of the polynomial $g_k(T)=\prod_i(T-\alpha_i^k)$ are distinct. Different positive powers $k,j$ have disjoint root sets. Indeed a common root would identify an embedding carrying $\alpha^k$ to a conjugate of $\alpha^j$, and equality of their absolute logarithmic heights forces $k=j$. All $g_k$ here are monic integer polynomials. For a prime $\ell$, the congruence $g_\ell\equiv g\bmod\ell$ gives $`\ell^d\mid\mathop{\mathrm{Res}}(g,g_\ell)`$.

The inner product uses the kernel $-\ln|1-rz\overline w|$. For nonzero $a,b$ and their folded versions $z,w$, this kernel is at most
```math
 -\ln|a-b|+\ln^+|a|+\ln^+|b|+s/(2d).
```
This follows from $|a-b|\le\max(1,|a|)\max(1,|b|)|1-z\bar w|$ and $|1-ru|^2\ge r|1-u|^2$ on the closed disk. Consequently, for distinct $`k,j\in\{1\}\cup\mathcal L`$,
```math
  d^{-1}\langle v_k,v_j\rangle
  \le s/2+(k+j)\tau-d^{-1}\ln|\mathop{\mathrm{Res}}(g_k,g_j)|.
                                                                  \tag{2}
```
The right side is $O(s)$ for distinct primes and at most $-\ln Y+O(s)$ for $k=1$ and $j$ prime. The discriminant of each $g_k$ is a nonzero integer. Adding its diagonal terms bounded by $-\ln(1-r)$ yields $`\|v_k\|^2/d\le\ln(2d/s)+s/2+2k\tau=O(\ln d)`$ uniformly. For the last estimate it suffices that $\ln(1/s)=O(\ln d)$, which follows, for example, from the usual degree bound $\tau\gg(\ln\ln d/\ln d)^3$. [Degree bound and precise hypotheses](https://www.mathnet.ru/eng/mzm1729)

## Removing the small cyclotomic orders

Write $P=I-Q$, $b_m=\varphi(m)$ and $G_{mj}=\langle u_m,u_j\rangle$. Put $J=\ln(d/H^2)\asymp\ln\ln d$. The matrix satisfies $`G\succeq c_0 J\mathop{\mathrm{diag}}(b)`$. Here are the details at this cutoff. All the primitive angles of orders through $H$ are separated by at least $H^{-2}$ in turns. For real weights $t_i$ on the angles $x_i$, let $S_n=\sum_i t_i e^{2\pi inx_i}$. The Fejér kernel of length $N$ has diagonal $N$, and its total absolute off-diagonal row sum is $O(H^4/N)$ by the separation and the bound $`1/(4N\|x\|^2)`$ at nonzero circular distance $`\|x\|`$. Removing the zero frequency costs at most $H^2\sum_i t_i^2$. Thus for $N\ge C H^2$ one has $\sum_{1\le n<N}|S_n|^2\gg N\sum_i t_i^2$. Divide by $N$ and sum over dyadic $N$ up to $d$. The total weight at $n$ is at most $2/n$ and $r^n\ge e^{-1}$ in this range. Take weights constant on each primitive order to get the Gram bound.

The matrix $A=G-(s/(2d))bb^{\mathsf T}$ still satisfies $A\succeq G/2$, since $\sum b_m\le H^2$ and $`bb^{\mathsf T}\preceq H^2\mathop{\mathrm{diag}}(b)`$. Its off-diagonal entries are nonpositive by the kernel estimate and the nonzero integer resultants of distinct cyclotomic polynomials. Hence $A^{-1}$ is entrywise nonnegative, as follows by expanding the inverse of $I-(I-A/t)$ with $`t>\|A\|`$.

Set $c_k=(\langle v_k,u_m\rangle)_{m\le H}$. The resultant against each cyclotomic polynomial is a nonzero integer, giving $c_k\le (s/2+k\tau)b\le 3s b$ entrywise. The Gram bounds and the norm estimate after (2) give
```math
 b^{\mathsf T}A^{-1}b\ll H^2/J,\quad
 c_k^{\mathsf T}A^{-1}c_k\le2\|Pv_k\|^2\ll d\ln d,\quad
 |c_k^{\mathsf T}A^{-1}b|\ll H\sqrt{d\ln d/J}.
```
Pair $3sb-c_k$ and $3sb-c_j$ using the entrywise nonnegative inverse. Expanding gives a lower bound for $c_k^{\mathsf T}A^{-1}c_j$ of order $-O(sH\sqrt{d\ln d/J}+s^2H^2/J)$. The rank-one inverse formula replaces $A^{-1}$ with $G^{-1}$ at an additional cost at most $O(sH^2\ln d/J)$. Since $H^2\le d/\ln d$, this proves the uniform estimate
```math
     \langle Pv_k,Pv_j\rangle\ge -O(ds/\sqrt J).
                                                                    \tag{3}
```
In particular the projection error is smaller than the $O(ds)$ allowance in (2) even for the moving prime interval.

## Averaging the powered vectors

Write $`U=\|Qv_1\|^2/d`$, $`V=q^{-1}\sum_{\ell}\|Qv_\ell\|^2/d`$, and $w=q^{-1}\sum_\ell Qv_\ell$. From (2) and (3),
```math
 -d^{-1}\langle Qv_1,w\rangle\ge\ln Y-O(s),\qquad
 d^{-1}\|w\|^2\le V/q+O(s).
```
Cauchy–Schwarz gives $(\ln Y-O(s))^2\le U(V/q+O(s))$. Set $E=U+V$. Then $E\gg\min(\sqrt q\ln Y,(\ln Y)^2/s)$. The prime number theorem gives $q\asymp Y/\ln Y\asymp\tau^{-2/3}$. Since $s=\tau^{1/3}\ln(1/\tau)$, the two displayed lower bounds have the same order and give (1).

For comparison, the elementary upper bound on $E$ here is $O(\ln d)$. It is compatible with (1) at presently allowed rates of decay of $\tau$. Both the scale of the smoothing and the growing set of primes are part of (1).
