# The expanding conjugates and height of an injective five-block map

Let $n=\lceil\log_2p\rceil$, $b=\lfloor\log_2n\rfloor$, and let $S_j(x)$ be the ordinary subset sums of the first $j$ powers of $x\in\mathbb F_p^\times$. Take $\operatorname{ord}_p(x)\ge n$ and $|S_b(x)|\le e^{b/4}$. For all sufficiently large such inputs there is a nontorsion algebraic unit $\alpha$ reducing to $x$ for which the native and modular word partitions agree through width $n$. Put $H=\ln M(\alpha)$. If, for any $u\in\mathbb F_p$, the map

~~~math
        S_n(x)^5\longrightarrow\mathbb F_p,\qquad
        (a_0,\ldots,a_4)\longmapsto\sum_{i=0}^4u^ia_i
~~~

is injective, then $M(\alpha)<1.1486997$. If at most five of its conjugates expand, the sharper bound is $M(\alpha)<2^{1/5}=1.1486983549\ldots$. The same sharp bound holds when at most five conjugates contract. The tests apply to the finite Euler product $u$ in the five-block problem. [Short-prefix transfer and the Euler product](packing-ordinary-subset-sums-with-a-finite-euler-product.md#the-all-prime-block-bound)

## Five expanding directions

Let $K_j(z)$ count the native binary endpoints at $z$ and put $g(z)=\inf_{j\ge1}(\ln K_j(z))/j$. This is the asymptotic support rate by concatenation. Since $p<2^n$ for every odd prime, five-block injectivity and exact transfer give the strict inequality

~~~math
                  g(\alpha)\le \ln K_n(\alpha)/n < (\ln2)/5 .          \tag{1}
~~~

For $t\ge1$ write $e_t=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)]$. Let $L_t(\alpha)$ sum the largest $t$ positive logarithms of conjugate moduli, using all the expanding conjugates if there are fewer than $t$. Complex conjugates count individually. The existing stride theorem with digit cap one gives

~~~math
                 g(\alpha)\ge\min\{(e_t/t)\ln2,\ L_t(\alpha)\}.
~~~

Its alternatives come from the stride-$t$ binary word. If that word has no collision, $e_t$ independent residue classes of positions contribute $(e_t/t)\ln2$. A collision makes the two first-digit pieces of its expanding attractor intersect. The connected pieces in the $t$ shifted copies then give positive projected volume on the chosen directions, hence rate at least $L_t(\alpha)$. The theorem permits a real projection of a single coordinate from a complex pair. [Stride theorem, equation (1)](../2026-12-11/how-a-stride-collision-bounds-the-largest-expanding-conjugates.md)

Taking $t=5$ in (1) therefore forces the product of the five largest expanding moduli to be strictly below $2^{1/5}$. Reversal of the word gives $g(\alpha^{-1})=g(\alpha)$, so the five largest reciprocal contracting moduli obey the same bound. More generally, for **every** $t\le5e_t$, both $L_t(\alpha)$ and $L_t(\alpha^{-1})$ are strictly below $(\ln2)/5$. Thus the height bound is sharp whenever all expanding or all contracting conjugates fit within any such $t$. In particular, if $[\mathbb Q(\alpha):\mathbb Q(\alpha^e)]=e$ and $\alpha^e$ has at most five expanding conjugates, use $t=5e$. The tower law gives $e_t\ge e$, and each conjugate of $\alpha^e$ has precisely $e$ extensions. This includes source degrees and expanding-conjugate counts with no fixed upper bound.

For a fixed unit with $H<(\ln2)/5$, the finite Euler product actually gives injective five-block maps at a positive proportion of sufficiently large primes, by the norm comparison in the packing theorem. This accounts for the sharp height boundary in the indicated classes. [Fixed-source implication](packing-ordinary-subset-sums-with-a-finite-euler-product.md#the-five-block-question)

## A height ceiling for all signatures

Write $\Theta(v)=\sum_{j\in\mathbb Z}e^{-2\pi^2v j^2}$. The native Gaussian estimate with four groups of power rows gives, at every width,

~~~math
       \frac{\ln K_n(\alpha)}n\ge B_4(H)
        :=H-\frac14\ln\frac{\Theta(2e^{-8H})}{\Theta(2)} .             \tag{2}
~~~

Indeed choose $k=4e$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$, so the powered unit has logarithmic measure $4H$. At a width $kj$, Hölder's inequality on the four groups and the Gaussian collision estimate give collision probability at most $[e^{-4H}\Theta(2e^{-8H})/\Theta(2)]^{ej}$. Reciprocal collision probability bounds the support from below. Concatenating $k$ copies of a width-$n$ word gives (2) for arbitrary $n$. [Power-row construction and support estimate](../2026-12-15/a-two-width-support-test-for-geometric-subset-sums.md#the-exponential-error-in-the-native-support-estimate) · [Gaussian comparison, equation (6)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

The function $B_4(H)$ is strictly increasing. With $a=e^{-4H}$, Poisson summation gives $a\Theta(2a^2)=(4\pi)^{-1/2}\sum_{j\in\mathbb Z}e^{-j^2/(4a^2)}$, which strictly decreases as $H$ increases.

Take $R=11486997/10^7$. The following rational comparisons suffice.

~~~math
     870000(R^5-2)>5R^5,\qquad
     4(157/50)^2>13R^8,\qquad
     (2718/1000)^{13}>440000 .
~~~

The first gives $\ln R-(\ln2)/5>1/870000$ by $\ln s\ge(s-1)/s$ for $s\ge1$. Using $\pi>157/50$ and $e>2718/1000$ (the latter already follows from the exponential series through degree six), the other two give $q=\exp(-4\pi^2/R^8)<1/440000$. Since $\Theta(2)\ge1$ and $\sum_{j\ge1}q^{j^2}\le q/(1-q)$, the subtracted term of (2) at $H=\ln R$ is at most $q/(2(1-q))<1/879998$. Consequently $B_4(\ln R)>(\ln2)/5$, proving $M(\alpha)<R$ under injectivity. This places every possible excess above the sharp boundary in an interval of width less than $0.00000135$. The five-block assertion for all retained inputs remains open.
