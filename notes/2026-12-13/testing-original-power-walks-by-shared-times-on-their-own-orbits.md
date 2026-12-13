# Testing original power walks by shared times on their own orbits

Let $n=\lceil\log_2p\rceil$, $\Phi_x(h)=n^{-1}\sum_{i<n}\exp(2\pi i h x^i/p)$ and $F(v)=(\ln v/\ln\ln v)^3$ for large $v$. Fix $0<\gamma<1/2$ and $0<\xi<1$. A set of integer starting times $J\subset[0,p^\xi]$ passes the test if for every $x$ of order at least $p^\gamma$ and every $h\ne0$, at least one actual window satisfies
```math
 \left|\frac1n\sum_{i=0}^{n-1}e^{2\pi i h x^{t+i}/p}\right|<1-1/n,
                         \qquad t\in J.                                      \tag{1}
```
The times, measured in original power positions, are shared by all multipliers and all starting frequencies. Write $K_p$ for the least size of such a set. Define $\mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)$ over nontorsion algebraic units. Then
```math
     \limsup_{p\to\infty}\frac{K_p}{F(n)}
        =\frac{\ln2}{\mathcal D}\le\frac{4\ln2}{9},\qquad
     \limsup_{p\to\infty}K_p<\infty
         \quad\Longleftrightarrow\quad\text{Lehmer's conjecture}.             \tag{2}
```
The quotient on the right is zero for infinite $\mathcal D$. The first equality holds also for some horizon $p^{o(1)}$ tending to infinity, by choosing a decreasing decimal exponent sufficiently slowly. No fixed-rate effective subpower horizon is asserted in this deduction. In either upper bound the selected windows can be required to be disjoint. Compare the count with unrestricted frequency multipliers. [Unrestricted tests](one-multiplicative-pattern-testing-every-unsigned-power-walk-at-a-prime.md)

## A short random time with small additive Fourier coefficients

Put $\rho=\min(\gamma,\xi)/2$. Choose an integer $s>2$ with $s\rho>2$, and take $m=\lfloor p^\rho\rfloor$. Let $T$ be the sum of $s$ independent uniform integers from $0$ through $m-1$. Thus $T\le s(m-1)\le p^\xi$ for large $p$. For all eligible $x$, all $z\ne0$, and some $\eta>0$ depending only on $\gamma,\xi$,
```math
                     |\mathbb E e_p(z x^T)|\le p^{-\eta}.                    \tag{3}
```
Indeed the sets of the first $m$ powers have size $m$ by the order condition. Scale the first set by $z$. Their product at independent draws is $z x^T$. Apply Bourgain's multilinear exponential-sum theorem over the prime field with parameter $\rho/2$. Each set has size greater than $p^{\rho/2}$, and the product of the sizes exceeds $p^{1+\rho/2}$. The same distribution for the integer $T$ works for all $x$. [Bourgain, *On Exponential Sums in Finite Fields*, Theorem A](https://www.math.ias.edu/files/avi/Bourgain_expon2.pdf#page=1)

Let $Q_x=p^{-1}\sum_h|\Phi_x(h)|^{2n}$. The function $|\Phi_x|^{2n}$ is the characteristic function of the difference of two walks with $n$ independent uniform steps in the original list. Its Fourier coefficients are nonnegative, sum to one, and the constant coefficient is $Q_x$. Apply (3) term by term, absorbing the initial frequency $h\ne0$. Markov's inequality gives an absolute $C$ with
```math
    \Pr\big\{|\Phi_x(hx^T)|\ge1-1/n\big\}
                      \le C(Q_x+p^{-\eta}).                                  \tag{4}
```
Here $(1-1/n)^{-2n}$ stays bounded. Thus the error in comparing one random time against the full-field trace is exponentially small in $n$.

## Choosing one set of times

Write $f=F(n)$. For each $0<D_0<\mathcal D$ the scalar moment theorem gives $Q_x\le\exp(-D_0 n/f)$ uniformly at all eligible multipliers for large $p$. Also $Q_x\le e\exp(-c b_x)$ for an absolute $c>0$, where $b_x$ is the dissociated rank of the original $n$ sites. In fact the scalar moment comparison gives $Q_x\le e C_x^{\tanh(1/2)}$, where $C_x$ is the fair binary collision probability. Conditioning on the complement of a largest dissociated subset bounds the largest fair binary atom, and hence $C_x$, by $2^{-b_x}$. [Moment comparison and its sharp scalar exponent](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md)

The multipliers with $Q_x>\exp(-n/\sqrt f)$ have $b_x=O(n/\sqrt f)$. The measured-rank count bounds their number at this prime by $\exp(O(1+n/f))$. Take $k=\lceil vf\rceil$ independent copies of $T$, where $vD_0>\ln2$. For these exceptional multipliers the union bound from (4) over all $h\ne0$ is at most
```math
       \exp[\ln p+O(n/f)-kD_0 n/f+O(k)]=o(1).
```
For all other multipliers sum over at most $p^2$ pairs to get at most $p^2\exp[-kn/\sqrt f+O(k)]=o(1)$. The bound $p^{-\eta}$ in (4) is negligible on both scales. The largest atom of $T$ is at most $1/m$ by conditioning on the other summands. The probability of two chosen times within $n$ of one another is $O(k^2 n/m)=o(1)$. This proves the first upper bound in (2). For the assertion about a subpower horizon, apply this upper bound successively with $\xi=1/j$ and a sequence of $v$ decreasing to $\ln2/\mathcal D$. Choose increasing prime-size cutoffs after which each bound holds. [Measured-rank count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

Under Lehmer the same measured-rank theorem gives $b_x\gg n$. Otherwise its lift would give nontorsion units of logarithmic measure tending to zero. Thus (4) is $\le\exp(-c' n)$ for a fixed $c'>0$, including its Fourier error, and any sufficiently large fixed number of times makes the $p^2$ union bound tend to zero. This proves the bounded upper assertion at the stated fixed horizon exponent.

## Reductions with high order and a lower bound for all times

At a reduction of a fixed nontorsion unit of degree $d$ and $H=\ln M(\alpha)$, there are arbitrarily large primes of order above $p^\gamma$. In each sufficiently large dyad, a positive proportion of the primes admit a root of its monic polynomial. Primes in $(X,2X]$ having even one such root of order at most $(2X)^\gamma$ divide one of the nonzero norms $N(\alpha^j-1)$ through that bound, with log absolute norm at most $d\ln2+jH$. Their number is $O((dX^\gamma+H X^{2\gamma})/\ln X)=o(X/\ln X)$ for fixed $d,H$. At varying degrees for a sequence attaining finite $\mathcal D$, use the same norm exclusion in the degree-scale reducing interval with $\ln p=L+O(1)$, $L=d(\ln d)^4$. The available number of primes is $\exp(L-O(d\ln d))$ and the exclusions cost at most $\exp((2\gamma+o(1))L)$. In particular the extra multiplicative-order condition preserves witnesses on both scales. [Degree-scale prime supply and the support estimate](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

At each of these marks, the lower bound for unrestricted frequency tests applies even to directions chosen separately at that mark. More explicitly, let $Q=p^{-1}\sum_h |\Phi_x(h)|^{2n^2}$. The native support bound gives $Q\ge\exp[-nH-d\ln(2+4n^2)]$. For any prescribed $k$ nonzero directions, the mean of the product of the $k$ moments over $h$ is at least $Q^k$, by the nonnegative Fourier coefficients. Outside their simultaneous annuli the product is at most $e^{-2n}$, and the zero character contributes $1/p$. Thus if $Q^k>1/p+e^{-2n}$ some nonzero $h$ survives all directions. This applies in particular to $x^t$ at *any* prescribed times. At degree-scale reductions $F(n)/F(d)\to1$ and $d\ln n=o(n/f)$, so every $k\le vf$ fails along this sequence whenever $v\mathcal D<\ln2$. For a fixed $k$ every $k$ fails at infinitely many primes if a fixed source with $kH<\ln2$ exists. This proves both lower assertions in (2). In particular four times always fail along some infinite sequence, by the degree-ten unit of measure $1.1762808\ldots$.

There is a separate lower bound on the *last position* needed, regardless of the number of tests. Write $B_p$ for the least nonnegative $B$ such that using every $0\le t\le B$ passes (1) for all eligible $x,h$. Then
```math
              \limsup_{p\to\infty}\frac{B_p}{nF(n)}
                       \ge \frac{\ln2}{\mathcal D}.                         \tag{5}
```
For every fixed nontorsion unit with $H<\ln2$, one also has $\limsup B_p/n\ge\ln(2)/H-1$. In particular a uniform linear horizon would imply Lehmer's conjecture.

To see this, consider the single long word on $N=n+B$ positions. If its phase sum has modulus at least $N-1$, then every length-$`n`$ subwindow has phase sum of modulus at least $n-1$, by deleting $N-n$ terms of modulus one. Take $s=\lceil nN\rceil$. Its normalized moment at exponent $2s$ is at least $\exp[-NH-d\ln(2+4s)]$ by native support packing, while outside the long annulus the integrand is at most $e^{-2n}$. Thus a nonzero character passes every short window if $NH+d\ln(2+4s)<\ln p$ with a margin tending to infinity. At the degree-scale primes take $B=\lfloor vnF(n)\rfloor$ for each $v\mathcal D<\ln2$. At fixed-source primes take $B=\lfloor vn\rfloor$ for each $0<v<\ln(2)/H-1$. This proves the assertions. The upper bound on the number of windows does not supply a positive uniform exponent for the subset sums at the original multiplier.

## Exact number of adjacent blocks at a fixed algebraic source

For a fixed nontorsion algebraic unit $\alpha$, put $H=\ln M(\alpha)$ and $k_\alpha=\lceil\ln(2)/H\rceil$. In fact $k_\alpha H>\ln2$. The Mahler measure is an algebraic unit: grouping the nonreal conjugates in pairs, it is up to a sign the product of the conjugates outside the unit circle. Thus its positive integer power cannot equal two.

At every sufficiently large reducing prime and every root $x$ of its polynomial, fewer than $k_\alpha$ tests always fail, even with arbitrary directions. At all such reductions if there is a unit-circle conjugate, and at all outside a relative-density-zero set of primes for every other fixed unit, **exactly $k_\alpha$ adjacent blocks suffice**. Their starts are
```math
                        0,n,2n,\ldots,(k_\alpha-1)n .                        \tag{6}
```
This statement permits any order at the root. For a fixed nontorsion unit, $`x\notin\{0,1\}`$ at all sufficiently large primes. The lower bound follows from the preceding fixed-source moment calculation. The zero-test case for $k_\alpha=1$ is immediate.

For the upper bound write $W_N$ for the least $`\sum_{j<N}\|g x^j/p\|^2`$ over $g\ne0$, with distance to the nearest integer. If the window at $t$ survives at $h$, its phases $z_j=e_p(hx^{t+j})$ have mean $z$ of modulus at least $1-1/n$. Hence $\sum_{j<n-1}|z_{j+1}-z_j|^2\le4n(1-|z|^2)\le8$. Each corresponding centered squared phase at $g=(x-1)h$ is at most $|z_{j+1}-z_j|^2/16$, and the last squared phase costs at most $1/4$. Thus failure of all $k$ tests gives $W_{kn}\le3k/4$.

Let $u$ be the number of conjugates of $\alpha$ on the unit circle. For $u>0$, the fixed-source bounded-energy result says that $W_N\le C$ for any fixed $C$ forces $e^{NH}N^{u/2}/p=O_{\alpha,C}(1)$, uniformly at every reduction. With $k=k_\alpha$ and $N=kn$ this ratio diverges. If $u=0$, use the fixed-source sparse-carry estimate at $N=kn$: whenever $kH>\ln2$, outside $O_\alpha(X^{1-\sigma_\alpha})$ primes per dyad the minimum $W_{kn}\gg_\alpha n$ at every reducing root. Both estimates contradict simultaneous survival in (6). [Every-prime bounded-energy estimate with a unit-circle conjugate](the-last-width-with-a-large-binary-fourier-coefficient-at-every-reducing-prime.md#when-reduction-modulo-one-can-save-energy) · [Sparse-carry estimate for all signatures](../2026-12-09/shannon-time-mixing-at-reductions-of-a-fixed-algebraic-integer.md#counting-equal-carry-patterns-across-primes)

For a fixed source with $u>0$ and $H<\ln2$, the least possible last starting position at the individual root also has an every-prime formula,
```math
       B_{p,x}=\frac{\ln p-(u/2)\ln\ln p}{H}-n+O_\alpha(1).                \tag{7}
```
Indeed (6) first puts $N=n+B_{p,x}=O_\alpha(n)$. If all subwindows through width $N$ survive at a common $h$, cover the width by $\lceil N/n\rceil$ length-$`n`$ windows, with a possible overlap at the end. The adjacent-difference argument gives $W_N\le(3/4)\lceil N/n\rceil=O_\alpha(1)$. Conversely, $W_N\le1/(2\pi^2)$ makes every length-$`n`$ subwindow survive at its minimizing frequency, since the total real-part deficit is at most $2\pi^2 W_N$. The fixed-source energy bounds place the last width with either fixed bound at $(\ln p-(u/2)\ln\ln p)/H+O_\alpha(1)$. Simultaneous survival is decreasing in $N$, and taking the first succeeding time changes the width by one. This proves (7).

For Lehmer's degree-ten Salem number $\tau$, every sufficiently large reducing prime and root needs exactly **five** tests, and the five consecutive nonoverlapping blocks in (6) attain the minimum. The least possible last start is $(\ln p-4\ln\ln p)/\ln\tau-n+O_\tau(1)$. Both conclusions fix the algebraic source before letting the prime grow. A uniform bound on these optimal counts over varying sources would give the Mahler gap.
