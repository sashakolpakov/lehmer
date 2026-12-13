# The critical rate for two dilates and a fixed digit alphabet

Let $A_m(y)$ be the ordinary subset sums of $1,y,\ldots,y^{m-1}$, including zero. Fix an integer $B\ge1$. Write $S=B A_m(y)$ for its $B$-fold sumset, equivalently the set of words with digits $0,\ldots,B$. At a prime $p$ put $n=\lfloor\log_2p\rfloor$, $m=\lfloor n/2\rfloor$. Take $y$ of odd order $L>p^{1/3}$, and let $x=y^{(L+1)/2}$ be its square root in its own subgroup.

Define $t_B$ as the infimum of real $a>0$ for which there are constants $c,\eta>0$ such that at least a fraction $\eta$ of the primes in every sufficiently large dyad admit
```math
         |S|\lt e^{am},\qquad |S+xS|=|S|^2,\qquad
                            |S+y^mS|\lt e^{-cm}|S|^2 .
```
Thus $t_1$ is the critical rate in the ordinary two-dilate test. For a nontorsion algebraic unit $u$ write $h_B(u)=\inf_{j\ge1}j^{-1}\log|B A_j(u)|$ and $H(u)=\log M(u)$. The infimum in the definition of $h_B$ is also the limit by submultiplicativity. Then
```math
       t_B=\inf_u h_B(u),\qquad
       0\le H_*-t_{2K}\le 3\exp(-\pi K\sqrt{0.674})\quad(K\ge2),
       \qquad H_*=\inf_u H(u).
```
In particular the critical rate for sixteen copies of the ordinary subset sums differs from the full logarithmic Mahler infimum by less than $4\cdot10^{-9}$. There is also a multiplicative estimate that remains informative if $`H_*`$ is arbitrarily small:
```math
        (1-8L_K e^{-L_K})H_*\le t_{2K}\le H_*,
                 \qquad L_K=\pi K\sqrt{0.674},\quad K\ge2.
```
These formulas give the accuracy of the finite-group criterion. They do not determine a positive value for $`H_*`$.

## Every sufficiently small modular support has an exact arithmetic model away from few primes

Fix $0<a<(\log2)/2$, put $X=2^n$ and $N=e^{am}$. Except at
```math
                 X^{(2+\log_2 3)a/(2\log 2)+o(1)}
```
primes of the dyad, every $y$ of order $>p^{1/3}$ with $|B A_m(y)|<N$ has exactly the same width-$`m`$ digit partition as a nontorsion algebraic unit. This is an upper bound on the number of exceptions, and its exponent is strictly below one.

Indeed the binary support also has size below $N$. Among the words of width $\lceil\log_2 N\rceil+1\le m$ two agree. Their difference, after trimming and normalizing sign, is a monic signed polynomial with unit constant term and degree at most $\lceil\log_2 N\rceil$. There are at most $O(3^{\lceil\log_2 N\rceil})$ candidates and polynomially many irreducible factors per candidate. Choose a marked factor $P$. A cyclotomic factor of order $j$ would give $L\mid j$ and degree $\varphi(j)\ge\varphi(L)\ge\sqrt{L/2}$, exceeding the degree bound. Thus a root $u$ of $P$ is a nontorsion algebraic unit.

For each candidate factor choose distinct native endpoint representatives from $B A_m(u)$, taking all of them up to a maximum of $\lceil N\rceil+1$. Any nonzero difference from this list has nonzero integer norm of log absolute value $O_B(n\log(n+1))$: the degree is $O(n)$ and $M(P)$ is at most the Euclidean coefficient norm of the signed host, hence $O(\sqrt n)$. Remove prime divisors of these norms over all lists. There are at most $`3^{\lceil\log_2 N\rceil}N^2\mathop{\mathrm{poly}}_B(n)`$ exceptions. For a retained prime, a list longer than the measured modular support could not inject into that support. Thus the list contains all native endpoints and its reduction is injective. Evaluation is always surjective on the modular word sums. This gives equality of the entire partitions, including multiplicities. In particular $m^{-1}\log|S|\ge\inf_u h_B(u)$ there.

## Amplifying a fixed template up to the critical rate

For each fixed unit one has $h_B(u)\le H(u)$ by the archimedean box bound, and $`H_*<0.163`$ using the degree-ten Salem number. Hence $\inf h_B<(\log2)/2$. Fix any $a>\inf h_B$ and choose a nontorsion unit $u$ with $h_B(u)<\min(a,(\log2)/2)$. If $u=w^2$ in its own field then $w$ generates that field and $h_B(w)\le h_B(u)$: the even and odd sites give $|B A_{2j}(w)|\le|B A_j(u)|^2$. Extract such square roots until the seed is no longer a square in its field. Its positive log Mahler measure halves each time, so bounded-degree height finiteness ensures termination. Denote the resulting unit by $u$.

Put $Y_j=|B A_j(u)|$. Since $h_B(u)<\log(B+1)$, there is a nonzero relation with digits in $[-B,B]$, which can be trimmed to have nonzero constant coefficient. Shifting it by $j-1$ gives two different pairs in $(B A_j(u))^2$ with the same concatenation at width $2j$, once $j$ exceeds its degree. The two first coordinates differ by the constant coefficient times $u^{j-1}$. Thus $Y_{2j}<Y_j^2$ for all sufficiently large $j$.

Use the fixed-seed radical construction with a fixed large $b$ satisfying $Y_{2b}<Y_b^2$ and $\log Y_b/b<\min(a,(\log2)/2)$. Take the largest prime $q\le n/(2b)$ and a full relative degree $2q$ radical $z^{2q}=u$. Grouping sites modulo $q$ gives $\log|B A_m(z^2)|=q\log Y_b+o(q)$ and $\log|B A_{2m}(z^2)|=q\log Y_{2b}+o(q)$. The even and odd parts are independent over the field generated by $z^2$. The two native supports of width $2m$ therefore have size below $X^{1/2-\epsilon}$ for some fixed $\epsilon>0$. Simultaneous norm transfer, the positive-density odd-order reductions of the fixed seed and the order sieve apply exactly as for binary words: changing the digit bound to a fixed $B$ only changes the logarithmic norm bound by $O(n\log(B+1))$. This proves the required positive proportion in every large dyad and the identity for $t_B$. [Full radical and prime-selection proof](comparing-two-dilates-of-the-same-subset-sums-at-one-prime.md#odd-order-and-simultaneous-reduction)

## A finite digit distribution with a dimension-independent atom bound

Let $H=H(u)>0$, $r=e^{-H}$, $\delta=\sqrt{1-r^2}$, and for $t>0$ put
```math
                  D_K(t)=\sum_{j=-K}^K e^{-(tj)^2/2}.
```
For every width $m$ there is an independent identically distributed choice of digits in $[-K,K]$ for which each word-sum atom is at most
```math
                          \big(D_K(t)/D_K(rt)\big)^m.
```
Thus $h_{2K}(u)\ge\log(D_K(rt)/D_K(t))$ at every choice of $t$. The shift of the signed alphabet to $0,\ldots,2K$ preserves the support size.

For the proof start with the probability distribution $\rho(j)=e^{-(tj)^2/2}/D_K(t)$ and $Z=tj$. It satisfies $\mathbb E_\rho e^{vZ}\le e^{v^2/2}$ for all real $v$. For the full integer Gaussian this follows by completing the square and applying Poisson summation, which maximizes the periodized Gaussian at the zero shift. Truncation symmetrically on $|j|\le K$ can only decrease $\mathbb E\cosh(vZ)$.

The stable real companion for the strictly contracting conjugates, in controllability Gramian coordinates, has $|\det A|=r$ and $AA^{\mathsf T}=I-\delta^2 ee^{\mathsf T}$ for a unit vector $e$. Indeed subtracting the shifted Gramian from the Gramian gives a rank-one matrix; its nonzero eigenvalue after normalization is $1-r^2$ by the determinant. The companion satisfies the minimal polynomial of $u$. [Construction and its hypotheses](../../solved-conjectures/research/lehmer-mahler-measure/binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy)

For the actual input reweight $\rho(j)$ by $e^{\delta^2 Z^2/2}$ and normalize by $W=D_K(rt)/D_K(t)$. Starting with a standard Gaussian density $\phi$, take a step $v\mapsto Av+r\delta Z e$. Writing $v_1=e^{\mathsf T}v$ for the output coordinate, the density after the step, divided by $\phi(v)$, is
```math
          (rW)^{-1}\exp(-s^2/2)\,\mathbb E_\rho e^{s Z},
                         \qquad s=\delta v_1/r .
```
The preceding subgaussian inequality bounds this by $(rW)^{-1}$. Positivity bounds the density after $m$ steps by $(rW)^{-m}\phi$. At a center of a mixture component the density contributed by its atom of probability $p_0$ is $p_0 r^{-m}\phi(0)$. Thus $p_0\le W^{-m}$. Equal algebraic digit sums give equal vector word sums since the minimal polynomial vanishes at $A$ (reverse the independent digits if necessary). The same atom bound holds for the original arithmetic sums.

The same argument with a Rademacher $Z=\pm1$ gives $h_B(u)\ge(1-r^2)/2$ for every $B\ge1$. In this binary case translate and scale the two input values to the digits $0,1$.

## Explicit truncation and mesh errors

Suppose $rK\ge1$. Choose $t^2=2\pi/(rK)$ and put $L=\pi rK\ge\pi$. Poisson summation gives $D_\infty(v)=(\sqrt{2\pi}/v)(1+2\sum_{j\ge1}e^{-2\pi^2 j^2/v^2})$. At $t$ the relative surplus above $\sqrt{2\pi}/t$ is at most $2e^{-L}/(1-e^{-3L})$. At $rt$ the relative loss from truncating the full sum, measured in units of $\sqrt{2\pi}/(rt)$, is at most $e^{-L}/(\pi\sqrt{rK})$ by the Gaussian tail integral. Inserting these two bounds in the quotient gives
```math
               0\le H-h_{2K}(u)\le3e^{-L}.
```

For the relative estimate set $`V_K(v)=-v\,d\log D_K(v)/dv`$, the mean of $(vj)^2$ with weights proportional to $e^{-(vj)^2/2}$. For every $rt\le v\le t$ put $D=2\pi^2/v^2\ge L$. Differentiating the full Poisson sum gives
```math
       1-V_\infty(v)\le4D\sum_{j\ge1}j^2 e^{-Dj^2}\le5L e^{-L}.
```
The last estimate follows from $j^2\ge1+3(j-1)$ for integers $j\ge1$, $D\ge\pi$ and monotonicity of $D e^{-D}$. The omitted second moment divided by $D_\infty(v)$ is at most $\sqrt{2/\pi}(Kv+1/(Kv))e^{-(Kv)^2/2}\le 2L e^{-L}$, by integration on the decreasing tail and $Kv\ge\sqrt{2L}$. Therefore $V_K(v)\ge1-8L e^{-L}$. Integrating with respect to $dv/v$ between $rt$ and $t$ gives $h_{2K}(u)\ge(1-8L e^{-L})H$.

Finally take a sequence approaching $`t_{2K}\le H_*<0.163`$. For all sufficiently late terms $h_{2K}(u)<0.163$, so the binary bound above gives $r>\sqrt{1-2(0.163)}=\sqrt{0.674}$. The absolute and relative errors decrease as $L$ increases on the stated range. Passing to the infimum proves the two numerical estimates. The fixed-alphabet result here concerns the paired collision test and an explicit per-word atom distribution. [Earlier lower estimate for unrestricted finite-prime support](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md)
