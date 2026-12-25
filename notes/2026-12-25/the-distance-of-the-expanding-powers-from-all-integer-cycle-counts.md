# The distance of the expanding powers from all integer cycle counts

## The bound with no restriction on the correction

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $d$. Suppose no quotient of distinct conjugates is a root of unity. Write $H=\ln M(P)$ and suppose $H\to0$. For the roots $z$ of $P$ put

~~~math
 x_z=\frac z{\max(1,|z|)^2},\qquad
 s_k=\sum_z x_z^k,\qquad r_k=\sum_{|z|>1}(z^k-\bar z^{-k}),
 \qquad L=\ln(1/H).
~~~

For an integer $N$ use the squared norm and lattice

~~~math
 \|v\|_N^2=\sum_{k=1}^N\frac{|v_k|^2}{k},\qquad
 \Lambda_N=\left\{u_k=\sum_{m\mid k}m\lambda_m
                   \quad(1\le k\le N):\lambda_m\in\mathbb Z\right\}.
~~~

Each signed cycle of length $m$ contributes $\pm m$ at the multiples of $m$. Both the counts and the lengths of cycles are unrestricted. Equivalently, one may use power sums of the zeros minus those of the poles of any quotient of cyclotomic products, by factoring $X^m-1$ and using Möbius inversion.

**Theorem.** Write $`S=\|s\|_N^2`$ and $\rho=L\ln(N/d)/\ln N$. Uniformly for $d<N\le d^2$ with $\rho$ above a sufficiently large absolute constant,

~~~math
 \boxed{\displaystyle
   \min_{u\in\Lambda_N}\|r-u\|_N^2
     =\min_{u\in\Lambda_N}\|s-u\|_N^2
     =(1+O(\rho^{-1}))S
     \gg d H^{-1/3}\ln(1/H).}                                      \tag{1}
~~~

In fact, uniformly for **every** $u\in\Lambda_N$,

~~~math
  \boxed{\displaystyle
  |\langle s,u\rangle_N|\ll H^{1/16}\big(S+\|u\|_N^2\big)
              +\rho^{-1/2}\sqrt S\,\|u\|_N.}          \tag{2}
~~~

In particular one may take $N=\lceil d^{1+C_0/L}\rceil$ for a fixed sufficiently large $C_0$ to retain at least half of $S$. Taking $N=\lceil d^{1+1/\sqrt L}\rceil$ retains a fraction tending to one.

The sequences are real by conjugation. The ordinary traces $t_k=r_k+s_k$ belong to $\Lambda_N$. Indeed successively cancel the terms through degree $N$ of $\prod_z(1-zX)$ by dividing by powers of $1-X^m$ with integral exponents. Logarithmic differentiation gives the claimed divisor sums. Thus the two minima agree. Since $\rho\le L$, (2) and Young's inequality give $`\|s-u\|_N^2\ge(1-O(1/\rho))S+\|u\|_N^2/2`$ for small $H$. Test $u=0$ for the other direction. For the last inequality use the [short angular sum bound (3)](../2026-12-22/which-multiples-must-carry-the-angular-energy.md#partial-sums-and-abel-weights) at $K=d$.

For a Salem number $\beta$ the left side only needs $r_k=\beta^k-\beta^{-k}$. In general it only needs the expanding conjugates. The [earlier bound without a degree budget](../2026-12-23/a-full-logarithm-from-one-cluster-of-the-angular-traces.md#the-estimate) gives a lower bound of order $H^{-2}\ln(1/H)$ at its own cutoff. The ratio of the new lower bound to that scale tends to infinity by the [degree bound](a-weighted-circle-bound-for-the-full-binary-count.md#an-explicit-correction-at-every-multiplier). In particular $L=O(\ln\ln d)$, which we also use below.

## A finite calculation with integer cycles

Here $N$ is any sufficiently large integer and $0<\theta<1/4$. Set $J=\ln N$, $B=1+\ln J$, $`E=\|u\|_N^2`$ for $u\in\Lambda_N$. Write $\phi$ for Euler's totient and $c_q(k)$ for the sum of the $`k`$th powers of the primitive $`q`$th roots of unity. There exist real $a_q$ for $q\le N$ such that

~~~math
 \begin{aligned}
  u_k&=\sum_{q\le N}a_q c_q(k) \qquad(1\le k\le N^{1-\theta}),
  \\ \sum_q\phi(q)a_q^2&\le e^{C/\theta} E/J,\qquad
  \sum_q\phi(q)|a_q|\le e^{C/\theta} B E/J .
 \end{aligned} \tag{3}
~~~

The first norm estimate follows from linear algebra. The second one uses integrality to charge only the orders that can occur in the given cycles.

For $4\le X\le N$ and $0<\delta<1/4$ take a smooth cutoff $w$ equal to one through $1-\delta$ on $[0,1]$ and supported on $[-1,1]$. We use

~~~math
  b_q=\sum_{\substack{m\le X\\q\mid m}} w(\ln m/\ln X)\lambda_m,\qquad
  \sum_{q\le X}\phi(q)b_q^2\le e^{C/\delta}\frac E{\ln X}.         \tag{4}
~~~

For clarity, the matrix taking $u_k/\sqrt k$ to $\sqrt{\phi(q)}b_q$ is, by Möbius inversion,

~~~math
  \sqrt{\phi(q)/k}
     \sum_{\substack{r\ge1\\q\mid kr}}\frac{\mu(r)}r
                              w\left(\frac{\ln(kr)}{\ln X}\right).
~~~

This is the [smooth inverse matrix](../2026-12-22/removing-frequencies-up-to-the-square-root-of-the-degree.md#a-left-inverse-for-a-matrix-of-ramanujan-sums) with $Q=X$. We use all columns $k\le X$ and improve the dependence on $\delta$.

Put $J_0=\ln X$, $s'=(1-it)/J_0$, $T=1+|t|$. As in the [Gram calculation for the inverse](../2026-12-22/removing-frequencies-up-to-the-square-root-of-the-degree.md#bounding-the-inverse), let $B(s')$ replace the cutoff in the matrix by $(kr)^{-s'}$. For $\zeta(1+s') B(s')$ extend the tensor product in that calculation to rows with arbitrary nonnegative valuations at all primes through $X$, keeping the original columns. Adding rows increases the column Gram matrix in positive semidefinite order. The absolute entries of the **extended** Gram matrix are bounded by $C J_0$ times the product over primes $p\le X$ of kernels with diagonal one and off-diagonal entries

~~~math
   \epsilon_p p^{-|b-c|/2},\qquad
   \epsilon_p=\min(2,T\ln p/J_0),
~~~

for the valuations $b,c$ of the two column indices. Use the Schur test with weight

~~~math
   \prod_{p>4\sqrt T}(R_p/\sqrt p)^{v_p(k)},\qquad
        R_p=2\min(\sqrt T,\sqrt{J_0/\ln p})
~~~

on the primes through $X$. Small primes $p\le4\sqrt T$ cost at most $\exp(O(T^{1/4}))$ by bounding their product by $\prod(1+4/(\sqrt p-1))$. At each remaining prime we have $2\le R_p<p/2$. A decrease of valuation is possible only at $p\mid k$, and all decreases there cost at most $\epsilon_p/(R_p-1)$ in the local row sum beyond its diagonal. Increases cost at most $\epsilon_p R_p/(p-R_p)$. In particular,

~~~math
 \sum_{p\mid k,\ p>4\sqrt T}\frac{\epsilon_p}{R_p-1}
    \ll\sqrt T\sum_{p\mid k}\frac{\ln p}{J_0}\le\sqrt T,
 \qquad
 \sum_{4\sqrt T\lt p\le X}\frac{\epsilon_p R_p}{p-R_p}\ll\sqrt T .
~~~

For the latter, up to $X^{1/T}$ use $\sum_{p\le y}(\ln p)/p\ll\ln y$. Above it split $\ln p$ into intervals $(2^jJ_0/T,2^{j+1}J_0/T]$ for $j\ge0$. Each has reciprocal prime sum $O(1)$ by the same estimate, and $`R_p\ll\sqrt T\,2^{-j/2}`$. The Schur bound on the Gram matrix is therefore $C J_0\exp(C\sqrt T)$. The [reciprocal zeta bound (3)](../2026-12-22/removing-frequencies-up-to-the-square-root-of-the-degree.md#smooth-cutoff-and-euler-factors) gives

~~~math
              \|B(s')\|_{\rm op}\ll
                          J_0^{-1/2}T^2\exp(C\sqrt T).
~~~

Choose $M=\lceil C_0/\delta\rceil$ with a sufficiently large absolute $C_0$. Convolve the indicator of $[-1/2,1-\delta/2]$ with the law of the sum of independent uniforms of radii $c\delta\sqrt M/(M+j)^{3/2}$, $j\ge1$. Their sum of radii is below $\delta/4$ for small absolute $c$. The resulting $w$ has the required support and plateau. For Fourier inversion of $e^x w(x)$, the transform is bounded by an absolute constant and, when $T\ge C_1 M/\delta$, by

~~~math
                  C\exp(-c_1(\delta\sqrt M\, T)^{2/3}).
~~~

Indeed each tilted interval factor of radius $a$ costs at most $e^a\min(1,1/(a|t|))$, and at least $`c_2(\delta\sqrt M\, T)^{2/3}`$ such factors have $a|t|\ge2$ for sufficiently large absolute $C_1$. Fourier inversion superposes the matrices $B(s')$. Above that threshold the decay exponent dominates $2C\sqrt T$ by the choice of $C_0$, since its ratio to $\sqrt T$ is at least a constant times $\sqrt{\delta M}$. Below it the integral of $T^2\exp(C\sqrt T)$ is at most $\exp(O(1/\delta))$. This proves (4) after squaring.

Let $\mathcal D(X)$ consist of all divisors of all $m\le X$ with $\lambda_m\ne0$, and put $V(X)=\sum_{q\in\mathcal D(X)}\phi(q)$. If $q\in\mathcal D(X^{1-\delta})$, choose such a multiple $m\le X^{1-\delta}$. Inverting the sum defining $b$ gives

~~~math
       1\le|\lambda_m|
          =\left|\sum_{j:\,m\mid j}\mu(j/m)b_j\right|
          \le\sum_{j:\,q\mid j}|b_j|.
~~~

Summing with weights $\phi(q)$, using $\sum_{q\mid j}\phi(q)=j$ and Cauchy–Schwarz, gives

~~~math
   V(X^{1-\delta})\le\sum_j j|b_j|
      \ll B\sqrt{V(X)}\left(\sum_j\phi(j)b_j^2\right)^{1/2}.          \tag{5}
~~~

Here $b_j=0$ off $\mathcal D(X)$ and $j/\phi(j)\ll B$ for $j\le N$. For the latter, primes up to $J^2$ contribute $O(\ln J)$ by the [elementary reciprocal prime bound](../2026-12-22/a-restricted-bound-for-a-smooth-divisor-sum.md#the-positive-matrix-from-fourier-inversion), and the remaining primes have bounded product of the inverse local factors since there are at most $J/\ln2$ of them.

If $E=0$ the conclusion is immediate. Otherwise put $X_0=N^{1-\theta/2}$, $\delta_i=\theta/(8(i+1)^2)$ and $X_{i+1}=X_i^{1/(1-\delta_i)}$. All these widths lie between $\sqrt N$ and $N$ since $\prod_i(1-\delta_i)\ge1-\sum_i\delta_i>1-\theta/2$. For $F_i=V(X_i)J/(B^2 E)$, (4) and (5) give

~~~math
 \ln^+ F_i\le C/\delta_i+\tfrac12\ln^+ F_{i+1}.
~~~

Here $\ln^+x=\max(0,\ln x)$ for $x>0$, with $\ln^+0=0$. At fixed $N,E$ the $F_i$ are bounded because $V(N)\le N^2$. Iterating and summing $2^{-i}(i+1)^2$ proves $V(X_0)\le e^{C/\theta}B^2E/J$.

Finally take $a_q=b_q$ in (4) at $X=X_0$ with $\delta=\theta/2$. Every divisor of $k\le N^{1-\theta}$ lies on the plateau of the cutoff since $(1-\theta/2)^2\ge1-\theta$. Thus $\sum_{q\mid m}c_q(k)=m\mathbf1_{m\mid k}$ proves the first assertion in (3). Apply Cauchy–Schwarz on $\mathcal D(X_0)$ with the new bound on $V(X_0)$ to prove the last one.

## Pairing the compressed cycles with the folded roots

Now $J=\ln N$ and $L=\ln(1/H)$. Fix a sufficiently large absolute $A_0$ and set

~~~math
   \theta=A_0/L,\qquad T=N^{1-2\theta},\qquad Q=N^{1-\theta}.
~~~

Take $\rho\ge4A_0$, so $\ln(T/d)\ge\frac12\ln(N/d)$. In particular $d/T\le H$ and $Q/T=N^\theta$ grows faster than any fixed power of $J$ since $L=O(\ln J)$. Take $C=\sum_{q\le N}a_q C_q$ from (3), where $C_q$ is the sum of the point masses on the primitive roots of order $q$. Its power sums agree with $u_k$ through $Q$. We can take $A_0$ large enough that

~~~math
        W^2:=\sum_q\phi(q)a_q^2\le H^{-1/32} E/J,\qquad
        M:=\sum_q\phi(q)|a_q|\le H^{-1/32} B E/J .                     \tag{6}
~~~

On the circle let $\nu$ be the sum of the Poisson probabilities with moments $(e^{-1/T}x_z)^k$, one for each root. For a positive integer $i$ let $\nu_i$ denote pushforward by raising to power $i$. Use the pairing $\mathcal B$ given by the kernel $-\ln|1-z\bar w|$ on the circle. With at least one argument a smooth density, this pairs the positive Fourier coefficients with weights $1/k$ and takes the real part. In particular

~~~math
        A:=\mathcal B(\nu,\nu)
            =\sum_{k\ge1}e^{-2k/T}|s_k|^2/k\le S+o(1)\le 2S
~~~

by $|s_k|\le d$ and $N/T=N^{2\theta}$.

We use the [power and rotation estimates (7)](../2026-12-22/which-multiples-must-carry-the-angular-energy.md#testing-a-selected-family-of-cyclotomic-orders) with contraction $1/T$. With $h=H+d/T\le2H$ they give

~~~math
 \begin{aligned}
   \mathcal B(\nu_i,\nu_j)&\le \mathbf1_{i=j}A+(i+j)dh,
   \\ \mathcal B(\nu,C_q)&\le\phi(q)h .
 \end{aligned}                                                       \tag{7}
~~~

For different powered lists one uses the nonzero integral resultant, since their maximum root moduli differ and each list is a single orbit. On the diagonal sum the pairings of $\nu$ with all its rotations by $`i`$th roots of unity. Only the identity contributes $A$. For the other rotations, multiply $z-\zeta w$ over all ordered pairs of original roots $z,w$ and all nonidentity $`i`$th roots $\zeta$. The product is a rational integer by Galois invariance and nonzero by the quotient assumption. The second line uses the resultant against the cyclotomic polynomial. Damping a product of radii by $e^{-b}$ costs at most $b/2$ per pair since $|1-e^{-b}z|\ge e^{-b/2}|1-z|$ for $|z|\le1$.

We include the averaging step to handle arbitrarily many cycles of either sign. By splitting $C$ into positive and negative coefficients, it suffices to estimate the pairing for $a_q\ge0$, retaining the bounds in (6). Take primes $p\in[R,4R]$ with $R=H^{-1/4}$. Their number $m$ is $\gg R/\ln R$. Put $D_p=\sum_q a_{pq} C_q$, with zero coefficients beyond $N$. Its mass is at most $M$ and its coefficient norm is at most $W/\sqrt{p-1}$. Under the full pullback $`[p]^*`$ giving equal original weight to each preimage,

~~~math
     [p]^*(C+D_p)-C
~~~

has nonnegative coefficients at every order and mass at most $2pM$. For an order coprime to $p$ its own pullback suffices. Otherwise use the order divided by $p$ in $D_p$. The product formula over preimages gives $`\mathcal B(\nu,[p]^*C)=\mathcal B(\nu_p,C)`$. Hence (7) gives

~~~math
   Mh\ \ge\ \mathcal B(\nu,C)
      \ \ge\ \mathcal B(\nu_p,C)+\mathcal B(\nu_p,D_p)-2pMh .
~~~

The average $\bar\nu$ of the $\nu_p$ has energy at most $A/m+8Rdh$ by (7). Each individual energy is at most $A+8Rdh$. For either measure $\tau$ and any coefficients $b_q$ for $q\le N$, we have

~~~math
   \left|\mathcal B\left(\tau,\sum_q b_q C_q\right)\right|
       \ll\left(\sqrt{J\mathcal B(\tau,\tau)}+N^{-2}\right)
                   \left(\sum_q\phi(q)b_q^2\right)^{1/2}.               \tag{8}
~~~

Indeed apply the [Ramanujan matrix estimate (6)](../2026-12-19/iteration-of-the-angular-prime-averages.md#a-cyclotomic-measurement-and-its-operator-bound) through $N^3$. The rest is negligible by the moment bound $d e^{-k/T}$ and $\sum\phi(q)|b_q|\le N(\sum\phi(q)b_q^2)^{1/2}$. Average the preceding lower bound, applying (8) to $\bar\nu$ for the common term and individually for the others. The result for general signs is

~~~math
 |\mathcal B(\nu,C)|
  \ll RMh+W\left(\sqrt{J(A/m+Rdh)}
       +\sqrt{J(A+Rdh)/R}+N^{-2}\right)
  \ll H^{1/16}(S+E).                                                  \tag{9}
~~~

For the last step use (6), $S\gg d$, $A\le2S$, $B/J\ll1$ and $m\gg H^{-1/4}/L$. The small power of $H$ absorbs the cost in (6).

## Returning from the damped sum

For every real $T\le Y\le N$,

~~~math
     \sum_{Y\le k\le 2Y}\frac{|s_k|^2}{k}
                        \ll \frac{d+S}{\ln(T/d)}.                    \tag{10}
~~~

In fact $|s_k|^2$ with even extension and value $d^2$ at zero is the Fourier sequence of a positive measure, by convolving the original undamped folded measure with its reflection. For any integer $d\le b\le T$ the sum over an interval of length $b$ is at most a constant times $d^2+2\sum_{k\le b}|s_k|^2$. Center the triangular weights of the Fejér kernel of degree $b$ on the interval. Since the kernel is nonnegative the weighted sum is largest at center zero. Covering the interval from $Y$ to $2Y$ now bounds the left side by $O((d^2+\sum_{k\le b}|s_k|^2)/b)$. Average over $b$ with weights $1/b$. The numerator after summation is $O(d+S)$ by $\sum_{b\ge k}b^{-2}\ll1/k$. This proves (10), and the same proof covers $Y\ge T/2$.

For $k\le T$ use $1-e^{-k/T}\le k/T$. On successive halved intervals below $T$ the same interval proof with $b\le Y$ gives (10) up to a constant for $Y\ge\sqrt{Td}$. Smaller indices together contribute $O((d/T)S)$ after squaring the damping error. Above $T$ use (10) on $O(1+\ln(N/T))$ doubled intervals. Thus

~~~math
   \sum_{k\le N}(1-e^{-k/T})^2\frac{|s_k|^2}{k}
      \ll S\left(\frac dT+\frac{1+\ln(N/T)}{\ln(T/d)}\right)
      \ll S/\rho .                                                   \tag{11}
~~~

Here $\ln(N/T)=2A_0J/L$. Through $Q$ the moments of $C$ agree with $u_k$. In the damped pairing their entire tail beyond $Q$ costs at most $d M\sum_{k>Q} e^{-k/T}/k\ll N^{-2}E$ by (6). The damped inner product with $u$ from $Q$ to $N$ costs $O(N^{-2}\sqrt E)$ by Cauchy–Schwarz. Consequently (9), (11) and Cauchy–Schwarz give (2).

## Consequence for the ordinary binary sums

For an odd prime $p$ write $n=\lceil\log_2p\rceil$ and let $x$ have order at least $n$ in $\mathbb F_p^\times$. Write

~~~math
        g=\frac1n\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|.
~~~

Along any sequence with $g\to0$, the [lift followed by products within classes of conjugates](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers) gives polynomials satisfying our hypotheses with $d\le n/40$ and $0<H\le g$. The class product need not reduce to $x$. For $N=\lceil d^{1+C_0/\ln(1/g)}\rceil$ with sufficiently large absolute $C_0$, (1) gives

~~~math
 \boxed{\displaystyle
     \frac1d\min_{\lambda_1,\ldots,\lambda_N\in\mathbb Z}
       \sum_{k\le N}\frac1k
          \left|r_k-\sum_{m\mid k}m\lambda_m\right|^2
                   \gg g^{-1/3}\ln(1/g).}
~~~

In particular the error per degree diverges even if the integers are chosen after inspecting all the expanding powers. The result does not exclude such divergence. The existence of a positive absolute lower bound for $g$ remains open.
