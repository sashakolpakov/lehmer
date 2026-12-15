# The exact minimum at the two moving prime indices

Let $K_j(t)$ count the distinct sums of subsets of $1,t,\ldots,t^{j-1}$ in the field containing $t$, and put $K_0=1$. For an integer $w$ set $L=\ln\ln w$, let $q,r$ be the two largest primes at most $w/L$, and put $X=e^{w^2}$. Every prime in $(X,2X]$ has $\lfloor\sqrt{\ln p}\rfloor=w$ for large $w$. Define

~~~math
 M_w=\min_{X\lt p\le 2X}
     \min_{\substack{y,z\in\mathbb F_p^\times,\ y^q=z^r=x
                      \\ \mathop{\mathrm{ord}}_p(x)\ge w}}
                 \max\{K_w(y),K_w(z)\}.
~~~

For $`s\in\{q,r\}`$ write $w=s h_s+j_s$ with $0\le j_s<s$. Define the integer

~~~math
 N_s(\alpha)=K_{h_s}(\alpha)^{s-j_s}K_{h_s+1}(\alpha)^{j_s}.
~~~

For **every sufficiently large $w$** the following identity holds, with the right side over all nontorsion algebraic units.

~~~math
                M_w=\min_\alpha\max\{N_q(\alpha),N_r(\alpha)\}.       \tag{1}
~~~

The minimum on the right can be calculated by factoring signed polynomials of degree $O(\ln\ln w)$. A prime in the prescribed interval realizes it even when the minimizing polynomial changes with $w$.

## The common values at an individual prime

Fix $1<\lambda<e^{1/5}$ and put $b=\log_2\lambda$, $J=\max_{s=q,r}\lceil w/s\rceil$ and $m=\lceil bJ\rceil$. Factor all nonzero polynomials of degree less than $m$ with coefficients in $`\{-1,0,1\}`$ and nonzero constant term. Keep each distinct monic noncyclotomic irreducible factor $P$ for which both $N_q(\alpha),N_r(\alpha)<\lambda^w$ at a complex root $\alpha$ of $P$. Write $F_w$ for the product of the retained factors, with empty product one. The counts at $\alpha$ are finite integer calculations in $\mathbb Z[T]/(P)$.

At **every** sufficiently large prime $p$ of width $w=\lfloor\sqrt{\ln p}\rfloor$, the number of common values $x$ of order at least $w$ with $y^q=z^r=x$ and $K_w(y),K_w(z)<\lambda^w$ equals

~~~math
       \deg\gcd_{\mathbb F_p[T]}\!
         \left(F_w(T),T^{(p-1)/\gcd(p-1,qr)}-1\right).              \tag{2}
~~~

Here is why every such pair supplies a retained factor. The all-prime transfer gives nontorsion units $\gamma,\xi$ with the same width-$`w`$ counts as $y,z$, and conjugates may be chosen with $\gamma^q=\xi^r=\alpha$. The minimal polynomial of $\alpha$ vanishes at $x$ modulo $p$. Write $H(\alpha)$ for its logarithmic Mahler measure, $D=[\mathbb Q(\alpha):\mathbb Q]$, and $g$ for the gcd of the coordinates of $\alpha$ in the free unit group of $\mathbb Q(\alpha)$. The transfer gives $g<\frac12\min(q,r)h_\lambda\ln^3(3w)$, where $h_\lambda=-\frac12\ln(1-2\ln\lambda)$. Since $q,r\sim w/L$, they cannot both divide $g$. For an index $s$ coprime to $g$, the norm down to $\mathbb Q(\alpha)$ shows that the corresponding preimage generates an extension of degree $s$. Its absolute degree is $sD<bw$, and its log measure equals $H(\alpha)<h_\lambda$. The unit-group bound now gives $g<\frac12 H(\alpha)\ln^3(3D)$ with $D=O(L)$. Thus both indices are coprime to $g$ for large $w$. Independence of the powers of each radical over $\mathbb Q(\alpha)$ separates the $s$ residue classes of digit positions. It gives $K_w(y)=N_q(\alpha)$ and $K_w(z)=N_r(\alpha)$. [All-prime transfer, order bound and unit-group argument](disjoint-large-powers-of-slow-multipliers-at-every-prime.md)

Whenever $N_s(\alpha)<\lambda^w$, at least one lane of positive multiplicity has length $i\le J$ with $K_i(\alpha)<\lambda^i$. Among the first $\lceil bi\rceil\le i$ binary digits there must already be a collision, by monotonicity of $K_i$ and $2^{\lceil bi\rceil}\ge\lambda^i$. Trimming the common initial power from the signed difference places the minimal polynomial on the list.

Conversely let $x$ be a scalar root of a retained $P$ and suppose $x$ has both types of preimage. Reduction can only identify subset sums. Grouping the digits by residue class gives $K_w(y)\le N_q(\alpha)$ for every $`q`$th root $y$ and $K_w(z)\le N_r(\alpha)$ for every $`r`$th root $z$. Every such $x$ has order at least $w$. Indeed $D<m$ and $M(P)\le\sqrt m$ since $P$ divides a signed polynomial of width at most $m$. For $1\le i\le w$ the nonzero norm of $\alpha^i-1$ has magnitude at most $2^D M(P)^i<p$. If $x^i=1$ its reduction would force $p$ to divide this norm. Finally the intersection of the two power subgroups in $\mathbb F_p^\times$ has order $(p-1)/\gcd(p-1,qr)$, and its elements are simple roots of the second polynomial in (2). This proves (2), including primes at which one of the power maps has several preimages.

## Realization by primes in each prescribed interval

The entire retained list splits simultaneously at some $p\in(X,2X]$ with $\gcd(p-1,qr)=1$. To see the uniformity, let $E$ be its splitting field, $n=[E:\mathbb Q]$, and $T=\ln X=w^2$. There are at most $m3^m$ factors, each of degree less than $m$, and the logarithm of each polynomial discriminant is $O(m\ln(2m))$ in absolute value by the discriminant bound $`|\mathop{\mathrm{disc}}P|\le D^D M(P)^{2D-2}`$. Since $m=(b+o(1))L$, both $\ln n$ and the sum of $\ln\ell$ over ramified primes $\ell$ are at most $\exp((b\ln 3+o(1))L)$. The field-degree bound here follows by multiplying the bounds $D!$ for the individual splitting fields. As $b\ln3<1$ and $\ln T=2e^L$, the local different bound $|\Delta_E|^{1/n}\le n\prod_{\ell\ \mathrm{ramified}}\ell$ gives

~~~math
              n,\quad |\Delta_E|^{1/n},\quad \ln(2|\Delta_E|)
                                      \ \le\ T^{o(1)}.
~~~

Effective Chebotarev therefore gives a proportion $1/n+O_A(T^{-A})$ of completely split primes among the primes in $(X,2X]$, for every fixed $A>0$. In fact its range condition $10n(\ln|\Delta_E|)^2\le T$ holds, and any exceptional real zero satisfies $1-\beta\gg1/\max(|\Delta_E|^{1/n},\ln(2|\Delta_E|))$. Both the exceptional term and the ordinary error are smaller than the stated error after division by the number of primes in the interval. For $E=\mathbb Q$ the splitting assertion holds directly. Brun–Titchmarsh discards a proportion $O(1/q+1/r)=O(L/\sqrt T)$ to exclude the two congruences, which leaves a positive proportion at this width since $1/n=T^{-o(1)}$. Distinct factors have disjoint simple roots in this interval for large $w$. Indeed their discriminants and pairwise resultants are nonzero integers of logarithmic size $O(m^2+m\ln(2m))<\ln X$, using $|a-b|\le2\max(1,|a|)\max(1,|b|)$ on conjugate pairs. Consequently the maximum of (2) over this interval is exactly $\deg F_w$. [Effective Chebotarev with the exceptional-zero estimate, Lemma 2](https://kurlberg.github.io/eprints/FixPoint_x%5Ex.pdf#page=6) · [Local discriminant bound and dyadic prime count](../2026-12-13/the-prime-distribution-of-two-slow-powers-at-unequal-strides.md#following-the-whole-catalogue-as-the-width-increases)

To prove (1), use $\lambda=6/5$. The degree-ten Salem unit $\tau=1.176280818\ldots$ has $K_i(\tau)^{1/i}\to\tau<6/5$. As both lane lengths tend to infinity, it gives a maximum strictly below $(6/5)^w$ for all large $w$. Hence an algebraic minimizer occurs on the retained list by the short collision argument. At a completely split prime from the preceding paragraph, any root of its polynomial has both preimages and eligible order. The reduction inequalities give the upper bound in (1). Any pair giving a smaller value would also be below $(6/5)^w$, so the all-prime transfer would give an algebraic candidate with this smaller maximum. This proves the reverse inequality. [Degree-ten growth rate and explicit lattice bound](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md)

## Recovering the ordinary minimum

Let $b_k=\min_\alpha K_k(\alpha)$ over nontorsion algebraic units, and put $k=\lfloor\ln\ln w\rfloor$. The prime number theorem with error $O(u\exp(-c\sqrt{\ln u}))$ for $`\pi(u)-\mathop{\mathrm{li}}(u)`$ gives at least two primes between $u(1-\exp(-c'\sqrt{\ln u}))$ and $u$, for any fixed $0<c'<c$ and all sufficiently large $u$. Apply this with $u=w/L$. Every lane has length between $k$ and $k+2$ for large $w$. Since $K_{k+2}(\alpha)\le4K_k(\alpha)$, (1) gives

~~~math
 \frac{\ln b_k}{k+2}\le\frac{\ln M_w}{w}
                     \le\frac{\ln b_k+2\ln2}{k}.
~~~

The lower bound uses $s\ge w/(k+2)$ lanes for each index. For the upper bound use any unit attaining $b_k$ and $s\le w/k$. Thus $(\ln M_w)/w$ tends to $`h_* = \inf_{\alpha,j\ge1}j^{-1}\ln K_j(\alpha)`$. Indeed block concatenation makes $\ln K_j(\alpha)$ subadditive for each fixed unit. Every $`b_k\ge e^{kh_*}`$, and the limsup of $(\ln b_k)/k$ is at most the limiting rate of each fixed unit. [Quantitative prime number theorem](https://arxiv.org/abs/2204.01980)

On a sparse sequence of widths the error is small enough to recover the **integer** $b_k$. Choose an integer $w_k$ in $[\exp(\exp k),\exp(\exp k)+2]$. At $w=w_k$ both indices satisfy $h_s=k$ and $1-ks/w=O(\exp(-c''\sqrt{\ln w}))$ for an absolute $c''>0$. This uses $0\le L-k=O(1/(w\ln w))$ and the two-prime estimate above. Writing $A=K_k(\alpha)$ and $B=K_{k+1}(\alpha)$, one has

~~~math
 \frac{\ln N_s(\alpha)}{w}
   =\frac{ks}{w}\frac{\ln A}{k}
      +\left(1-\frac{ks}{w}\right)\ln(B/A).
~~~

Both rates on the right belong to $[0,\ln2]$. Taking the maximum and then the minimum therefore gives $|k\ln M_{w_k}/w_k-\ln b_k|=O(k\exp(-c''\sqrt{\ln w_k}))$. Since $b_k\le2^k$, it follows that **$`b_k`$ is the nearest integer to $M_{w_k}^{k/w_k}$** for all sufficiently large $k$.

The finite calculation in (1) works at each width. The limit still involves unbounded $k$. For units of Pisot measure the minimum series is known exactly, and ordinary degrees through 49 suffice for the minimum series over units of stable degree at most 55. For the unrestricted series, proving $`h_*>0`$ would give the uniform gap, and remains open. [Exact minimum series for units of Pisot measure](the-exact-minimum-subset-sum-series-for-units-of-pisot-measure.md) · [Which degrees can change the unrestricted minimum](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md) · [A recurrence criterion for the integer threshold series](finite-degree-cutoffs-for-the-first-five-binary-support-thresholds.md#an-exact-stopping-rule-for-a-wilf-style-recurrence)
