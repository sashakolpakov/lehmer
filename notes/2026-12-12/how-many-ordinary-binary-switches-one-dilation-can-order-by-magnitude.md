# How many ordinary binary switches can one dilation order by magnitude?

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$. A switch between two binary words on a block of sites has difference $W(x)$, where $W$ has coefficients in $`\{-1,0,1\}`$ and degree less than $n$. Switches on disjoint blocks can be made independently. For $h\in\mathbb F_p^\times$, write $[hW(x)]_p$ for the centered integer representative. If their nonzero absolute values can be ordered so that each exceeds the sum of all preceding ones (a superincreasing sequence), and their total is less than $p$, then the subset sums of the switches are distinct modulo $p$. In any nonempty signed difference the largest term dominates, and the absolute value of the difference is less than $p$.

At almost every multiplier the number of ordinary bits decodable by this comparison is sublinear, even though a positive fraction of the original sites have distinct binary subset sums. More precisely, there are absolute $c,C>0$ with the following properties at every sufficiently large prime. Write $L=(n\ln n)^{1/2}$ and $D=(n^2\ln n)^{1/3}$.

* Outside at most $p e^{-cL}$ multipliers, every $h$ sees at most $CL$ different dyadic magnitude shells among the centered integers $[hx^j]_p$ for $0\le j<n$.
* Outside at most $p e^{-cD}$ multipliers, every $h$ and every family of disjoint signed switches see at most $CD$ shells among their nonzero centered integers. The blocks, their signs and the dilation can all depend on $x$.
* For every fixed $0<\eta<\sqrt2$, outside at most $p^{1-c_\eta}$ multipliers, some single $h$ makes the first $m=\lfloor(\sqrt2-\eta)\sqrt n\rfloor$ centered powers positive, with each more than twice the next and their total less than $p/2$. Thus the exponent $1/2$ in the single-site shell bound is sharp up to logarithmic factors.

The shells used here are $p2^{-j-1}<|a|\le p2^{-j}$ for integers $j\ge1$. A superincreasing sequence has at most two terms in each shell, since the first two already sum to more than the shell's upper endpoint. Both upper bounds therefore apply to superincreasing comparisons, even before imposing the total-size condition.

## A short integer relation among the smallest representatives

Suppose there are $k$ distinct occupied shells with $k=o(n)$. Choose one witness per shell. At least $\lfloor k/2\rfloor$ lie at depth $j\ge k/2$, with absolute value at most $p2^{-k/2}$. For single sites use weight bound $w=1$. For disjoint switches use $w=\lceil4n/k\rceil$. At most $k/4$ switches have weight greater than this, since the total weight is at most $n$. In either case at least $\lfloor k/2\rfloor-\lfloor k/4\rfloor$ sufficiently deep witnesses have weight at most $w$.

Choose $2\le b\le\lfloor k/2\rfloor-\lfloor k/4\rfloor$ of these witnesses $W_i$, with centered values $y_i=[hW_i(x)]_p$. Put

```math
                A=\left\lceil(4bp2^{-k/2})^{1/(b-1)}\right\rceil .
```

The integer sums $\sum_i u_i y_i$ for $0\le u_i\le A$ take at most $2bA p2^{-k/2}+1$ values, fewer than $(A+1)^b$. Two choices give the same integer, so $x$ is a root of $F=\sum_i c_i W_i$ with $|c_i|\le A$ and some $c_i\ne0$. Disjointness of the nonempty supports ensures $F\ne0$ over the integers, and $A<p$ makes its reduction nonzero. We use $b\to\infty$ below, which ensures $A<p$.

Each signed witness of weight at most $w$ can be specified by $w$ symbols from $2n+1$ possibilities, allowing padding. Each candidate $F$ has fewer than $n$ roots. Consequently the number of multipliers $x$ admitting such an arrangement, with no restriction on $h$, is at most

```math
           n(2n+1)^{bw}(2A+1)^b
           \ \le\ p\exp\left(-\tfrac12(\ln2)k+
                 O\big(n/b+bw\ln(3n)\big)\right).
```

For single sites take $k=\lceil C_0L\rceil$ and $b=\lfloor\sqrt{n/\ln n}\rfloor$. The error in the exponent is $O(L)$. For disjoint switches take $k=\lceil C_0D\rceil$ and $b=\lfloor\sqrt{k/\ln n}\rfloor$. The error is $O(n\sqrt{\ln n/k}+\sqrt{k\ln n})$. A sufficiently large absolute $C_0$ makes these errors at most $(\ln2)k/4$ in their respective ranges. A family occupying more shells contains one occupying exactly $k$. This proves both upper bounds.

## A prescribed sequence of magnitudes on the first powers

Put $\beta=2+1/m$, $t_i=\beta^{-i}/8$ and $\delta_i=t_i/(16m)$ for $0\le i<m$. Positive numbers in the intervals $[t_i-\delta_i,t_i+\delta_i]$ have successive ratios greater than two, since $\beta(1-1/(16m))>2(1+1/(16m))$. Their sum is less than $1/2$. We prove a stronger finite approximation statement. For the same multipliers, **every** set of target phases on the circle is attained by $hx^i/p$ to these coordinate tolerances for some $h\in\mathbb F_p$. For the displayed targets any such $h$ is nonzero.

Let $K_i=\lceil1/\delta_i\rceil$ and $s=4m$. Exclude roots of all nonzero integer polynomials $\sum_{i<m}v_i T^i$ with $|v_i|\le sK_i$. Since $\max_i sK_i<p$ for large $n$, the root bound costs at most

```math
       m\prod_{i\lt m}(2sK_i+1)
          \ \le\ \exp\left(\tfrac12(\ln2)m^2+O(m\ln(2m))\right)
          \ \le\ p^{1-c_\eta}.
```

Here $\ln K_i=i\ln\beta+O(\ln(2m))$ and $\ln\beta=\ln2+O(1/m)$. At a remaining multiplier, averaging any trigonometric polynomial of coordinate degrees at most $sK_i$ on $(hx^i/p)_{i<m}$ over $h\in\mathbb F_p$ gives its torus integral. Orthogonality kills every nonconstant Fourier monomial by the polynomial exclusion.

For $K\ge1$ let $f_K(u)$ be the $2s$-th power of the absolute value of $K^{-1}\sum_{a=0}^{K-1}e^{2\pi i a u}$, normalized to integral one. This nonnegative trigonometric polynomial has degree at most $s(K-1)$. Its unnormalized integral is at least $1/(8\pi Ks)$, since on $|u|\le1/(8\pi Ks)$ the averaged exponential is within $1/(4s)$ of one. For circle distance $`\|u\|\ge\delta`$, the geometric sum bound gives

```math
                  f_K(u)\le8\pi Ks(2K\delta)^{-2s}.
```

For arbitrary centers $\theta_i$, the product of the translated $f_{K_i}(u_i-\theta_i)$ has orbit average one, as does each product omitting a coordinate. Outside the target box some coordinate factor is bounded by $8\pi s(\max_i K_i)4^{-s}$. The orbit average of the full product on the complement is therefore at most $8\pi m s(\max_i K_i)4^{-s}<1$ for large $m$, since $\max_i K_i=O(m2^m)$. At least one orbit point belongs to the box. Taking $\theta_i=t_i$ proves the lower bound.

## Comparison with the ordinary support

For any fixed $0<a<1$, the first $\lfloor a\ln p/\ln3\rfloor$ sites are dissociated outside $O(n p^a)$ multipliers. Every nonzero signed difference there is a polynomial with fewer than $n$ roots, and there are at most $p^a$ such polynomials. The support at full width is generally even larger. For two independent fair binary words the identical pair event has probability $2^{-n}$. Every other difference vanishes at at most $n$ multipliers. Thus the mean collision probability over $x\ne0$ is at most $2^{-n}+n/(p-1)$. By Markov and Cauchy–Schwarz, outside at most $p e^{-\sqrt n}$ multipliers the support has size at least $p e^{-\sqrt n}/(3n)$.

All these statements hold simultaneously for a proportion tending to one even among primitive multipliers. Indeed there are $\varphi(p-1)\ge(p-1)/(1+\log_2(p-1))$ of those. The $`i`$th distinct prime divisor is at least $i+1$, giving the estimate from the product formula for $\varphi$. The comparison isolates the effect of requiring one centered integer lift to order the choices by magnitude. It leaves open the uniform exponential support question for high-order multipliers. [Independent ordinary block choices from collision entropy](../../solved-conjectures/research/lehmer-mahler-measure/independent-alphabets-on-disjoint-sites-of-one-binary-word.md)
