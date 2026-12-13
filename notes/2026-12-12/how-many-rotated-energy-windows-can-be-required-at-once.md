# How many rotated energy windows can be required at once

Fix a rational $q=a/b$ with $0<q<1/2$ and a finite $L\ge0$. Let $n=\lfloor\log_2 p\rfloor$ and prescribe an absolute halfwidth $0<w_p\le1/2$ with $\ln(1/w_p)=o(n)$. At a multiplier $x$ write
```math
 E_j(h)=\sum_{i=0}^{n-1}\sin^2(\pi h x^{i+j}/p),\qquad
 B_p(x)=\#\{h: |E_j(h)-qn|\le w_p\text{ at every }0\le j\le Ln\}.
```
Lehmer's conjecture is equivalent to the assertion that some $\epsilon>0$, on a relative-density-one set of sufficiently large primes, gives $B_p(x)\le p^{1-\epsilon}$ at every multiplier of order greater than $p^{1/3}$. Thus even requiring the same character to lie in the prescribed thin shell at **every integer shift** over a fixed multiple of the original width retains the whole difficulty. The forward implication is the one-window upper bound at $q$. [Dissociated positions and the unit-interval test](counting-one-unit-interval-in-the-power-cayley-spectrum.md#two-bounds-at-one-multiplier)

## An exactly periodic character at the prescribed energy

Start from a fixed nontorsion unit $u$ of degree $d$ and log measure $H$, primitive modulo roots of unity in its number field. Units with this property can be taken at arbitrarily small $H$ if Lehmer fails. Indeed write a unit as a root of unity times a power of a primitive element in the free part of its field's unit group. Passing to that element can only decrease its measure. Every radical $v^k=u$ then has full relative degree $k$; the prime-power exceptions in the binomial irreducibility criterion contradict primitivity, and $u=-4z^4$ would similarly make $-u$ the square of a unit. In particular $\ln M(v)=H$. [Primitive units and irreducible radicals of every degree](../../solved-conjectures/research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md)

Take $`k=b\,2^d`$ and $v^k=u$. As an additive group $\mathbb Z[v]$ is the direct sum of $v^r\mathbb Z[u]$, $0\le r<k$. The rank-$`d`$ order $\mathbb Z[u]$ has $2^d$ additive characters with values in $`\{0,1/2\}`$ in turns. Assign to the $k$ summands $2a$ full copies of this character group and fill all remaining summands with the trivial character. This defines a single character $\chi_0$ of $\mathbb Z[v]$ on its torus. At site $kt+r$ its phase is the assigned character of $u^t$. The element $u^t$ is a unit and is nonzero in $\mathbb Z[u]/2\mathbb Z[u]$. Exactly half of the characters in each full copy take value $1/2$ there. Hence every aligned block of $k$ sites has exactly $a2^d=qk$ phases $1/2$, and the remaining phases are zero.

Let $T$ be the multiplicative order of $u$ in the unit group modulo two. The entire observed sequence has period $P=kT$. Its total sine-squared energy in any $P$ consecutive sites is $qP$. Whenever $P\mid n$, **every** shift of the window at $\chi_0$ has energy exactly $qn$.

## Positive-density reductions following the periodic character

Put $D=kd$, $N=n+\lfloor Ln\rfloor$ and assume $(1+L)H<\ln2$. On the character torus of $\mathbb Z[v]$, consider the points within $\eta=c_D\sqrt{w_p/n}$ in phase of $\chi_0$ at every one of the first $N$ sites. Their Haar mass is at least
```math
     c_v\eta^D e^{-(N-1)H}
             =\exp[-(1+L)nH-o_v(n)].                                    \tag{1}
```
Indeed around any lift of $\chi_0$ restrict each real or complex embedding coordinate of its displacement to radius $c'_D\eta\max(1,|\sigma v|)^{-(N-1)}$. The trace formula gives the required bound at every site; the resulting box projects injectively to the torus for large $n$. Its volume gives (1) by the definition of Mahler measure, with complex coordinates counted twice. Since the original phases are zero or $1/2$, every single squared sine varies by at most $\pi^2\eta^2$, so each full window differs from $qn$ by at most $w_p/2$ for small $c_D$.

At a reducing prime for $v$, trace-dual rounding through $N$ sites gives total phase error $O_v((N^D e^{NH}/p)^{1/D})$. The strict measure inequality makes this exponentially small in $n$, hence $o(w_p)$. The sine-squared energy is Lipschitz in the sum of the phase discrepancies. The uniform prime frequency coupled to each of the preceding points therefore passes every test. At each such prime of width divisible by $P$,
```math
              B_p(x)\ \ge\ p\,\exp[-(1+L)nH-o_v(n)] .                   \tag{2}
```
For fixed $v$ the completely split primes in dyads $[2^n,2^{n+1})$ with $P\mid n$ have positive lower relative prime density. Chebotarev gives the usual splitting density inside each such dyad; before any sufficiently large $X$ there is a whole selected dyad with left endpoint at least $X/2^{P+1}$. Removing primes with any reduction of order at most $p^{1/3}$ costs relative density zero by the norms of $v^j-1$. In (2) one can therefore require the order condition on a set that meets every density-one set of primes in positive lower density. If Lehmer fails, given any proposed $\epsilon$ choose $H$ so small that $(1+L)H<\epsilon\ln2$. Formula (2) contradicts the purported saving. [Rounding estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#coupling-the-finite-characters-to-haar-measure)

## Independent costs for separated windows

For comparison, fix any nontorsion unit $y$ of degree $d$ and log measure $H$ and a fixed integer $m$ with $mH<\ln2$. Choose $m$ windows of length $n$, successive windows separated by $g_n=o(n)$ unused sites as specified below. For fixed target energy proportions $0<q_i<1/2$ and the same halfwidths $w_p$, every sufficiently large reducing prime satisfies
```math
 \frac1n\ln\Pr_h\big\{|E_{j_i}(h)-nq_i|\le w_p
                          \text{ for all }1\le i\le m\big\}
            \longrightarrow-\sum_{i=1}^m I_y(1-2q_i),                    \tag{3}
```
where $j_i=(i-1)(n+g_n)$ and $I_y$ is the native upper-tail rate for the cosine average. To see this let $B=\lceil n^4/w_p^2\rceil$ and $g_n=\lceil d\ln(4mnB)/H\rceil$. For $s\in[0,1]$ let $P_c(s)$ be the probability that $`\mathop{\mathrm{Bin}}(B,s)/B`$ lies within $c w_p/n$ of $q_i$. These are polynomials in the normalized energy $s$. The polynomials with $c=1/2,3/2$ sandwich the indicator of the prescribed shell up to additive error $O(e^{-n^2/2})$ by Hoeffding's inequality. Their native means have logarithm $-nI_y(1-2q_i)+o(n)$, by enclosing each in narrower and wider bands of comparable halfwidth and using the fixed-unit shrinking-band theorem. [A shrinking-band proof at every signature](how-changing-a-short-tail-places-characters-in-a-prescribed-spectral-band.md)

Each probe at a window uses Fourier words with digits of magnitude at most $B$. A modular zero across the whole list is a native zero: its nonzero norm would be at most $(mnB)^d e^{(mn+mg_n)H}<p$ eventually. At a native zero the final word must vanish on its own. At each expanding conjugate its magnitude is at most $mnB$ times $|\sigma y|^{-g_n}$ after division by the last window's initial power, and at all other conjugates it is at most $nB$. The absolute norm bound $(mnB)^d e^{-g_n H}<1$ forces zero. Removing one final word at a time proves factorization of the prime mean of every product of the probes into the individual native means. Their additive sandwich error is negligible compared with those products because $m$ is fixed. This proves (3).

At $q_i=1/4$ the single-window rate lies between $0.11/\lceil\ln2/H\rceil$ and $H/2$. The upper bound follows from the invariant mixture of Haar and the zero point, and the lower bound is the power-lane cosine estimate. Thus for $H\le(\ln2)/4$ taking $m=\lfloor(\ln2)/(2H)\rfloor$ makes the joint count at most $p^{1-0.11/(8\ln2)+o_y(1)}$. Here the total span grows proportionally to $n/H$. For a fixed number of windows their total cost is at most $mH/2$, and (2) covers even every overlapping window on any fixed multiple of $n$. [Source-uniform one-quarter upper count](how-additive-frequency-shifts-fill-thin-intervals-in-the-power-spectrum.md)
