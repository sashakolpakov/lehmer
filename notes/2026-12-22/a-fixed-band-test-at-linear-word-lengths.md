# A fixed band test at linear word lengths

At an $n$-bit prime $p$ take $`x\in\mathbb F_p^\times`$ of order at least $n$. For its first $n$ powers, starting at one, use

~~~math
       \Sigma=\left\{\sum_{i\in I}x^i:I\subseteq[0,n)\right\},
       \quad s=\frac{\log_2|\Sigma|}{n},\quad
       A=\ln(1/s),\qquad m=\lfloor A\rfloor .
~~~

Take a uniform ordered word of length $j$ on these powers with repetitions. Resample independently and uniformly at the same length and sum. Let $`X_j`$ be the expected number of original occurrences left after cancelling common indices with their multiplicities. Write $`X_0=0`$ and

~~~math
                        P_n(z)=\sum_{j=0}^{n}(1+X_j)z^j .
~~~

Everything below also holds with $`X_j`$ replaced by half the expected squared Euclidean distance between the two count vectors.

## A single length per band

**Sufficient inequality.** It suffices for uniform exponential growth to prove, on arbitrarily large integer bands $m$, for all sufficiently large widths depending on $m$ and all inputs in the band of order above $p^{1/3}$,

~~~math
           \boxed{\displaystyle
                X_{\lfloor n e^{-3m}\rfloor}
                                  \ge n\exp(-m^2).}                 \tag{1}
~~~

One can even replace $\exp(-m^2)$ here by $\exp(-e^{m/5})$. The fraction of sites drawn is fixed before taking the width large. A separate sufficient inequality at one Abel radius in the same bands is

~~~math
           \boxed{\displaystyle
              P_n\big(\exp(-e^{3m}/n)\big)
                                   \ge n^2\exp(-m^2).}              \tag{2}
~~~

Here one can replace $\exp(-m^2)$ by $\exp(-e^{m/6})$. Either inequality would suffice on its own. Both remain open.

The [previous Abel comparison](a-two-position-chain-interpolates-coordinate-capture.md#an-ordinary-generating-polynomial-at-one-radius) used a length fraction $1/\ln^2 n$ tending to zero with width. The new comparison uses a [two-sided contour estimate](a-two-sided-contour-bound-for-integer-relations.md) uniform in degree.

## Simultaneous estimates under failure

Suppose uniform exponential growth fails. There are absolute $`c,C,c_0>0`$ with the following property. For **every sufficiently large fixed integer** $m$ put $h=e^{-m}$. Given any fixed $`0<\delta<c_0 h^2`$, there are arbitrarily large inputs in band $m$ with order above $p^{1/3}$ on which both estimates below hold simultaneously at all indicated arguments.

~~~math
 \boxed{\begin{aligned}
    X_j/n &\le C\exp\big(-c(h^2/t)^{1/4}\big),
                  &&\delta\le t=j/n\le c_0h^2,
    \\ P_n(e^{-1/(nr)})/n^2
          &\le C r\left(n^{-1}+\exp\big(-c(h^2/r)^{1/5}\big)\right),
                  &&\delta\le r\le c_0h^2.
 \end{aligned}}                                                     \tag{3}
~~~

To see this, take the [independent choice of relation cost and support band](a-single-power-removes-all-short-signed-relations.md#prescribing-the-support-rate-and-the-cost-independently). We recall a detail about the quantifiers. We may require the input to be an exact reduction through length $n$ of a unit $\beta$ with $h/4\le H=\ln M(\beta)\le h$ and with no relation of cost below an arbitrarily prescribed integer $`K_*`$ at any width. Indeed, if this failed on bands tending to infinity, use the construction there with cost at least $`K_*`$ on each bad band. It gives $H\sim(\ln2)e^{-1/2}h$, inside this interval, and all word differences through length $n$ transfer by the norm bound. This contradicts the failure at those cutoffs.

Choose $`K_*`$ larger than $2+(h^2/\delta)^{1/4}+(h^2/\delta)^{1/5}$. On this same input we can use every integer $`2\le K\le K_*`$. The [uniform estimate (2)](the-exact-sparse-exponent-is-the-larger-side.md#the-upper-bound) gives

~~~math
                 X_j/n\le C\,2^{-K}
                 \quad\text{if}\quad
                          K^2\sqrt{j/n}\le c_1 h                    \tag{4}
~~~

for a small absolute $`c_1>0`$. For the first line of (3) take $`K=\lfloor c_2(h^2/t)^{1/4}\rfloor`$ with $`c_2`$ sufficiently small and $`c_0`$ sufficiently small that $K\ge2$.

For the second line put $z=(h^2/r)^{1/5}$ and use $`K=\lfloor c_2 z\rfloor`$. Through $j\le nr z$ we have $`K^2\sqrt{j/n}\le c_2^2 h`$ and hence (4). Later terms have total weight at most $Cnr e^{-z}$ by the geometric sum, using $nr\ge1$. There use $`X_j\le n`$. The constant terms in the polynomial cost $O(nr)$. This proves (3).

Taking $\delta=e^{-3m}/2$ now gives violations of both (1) and (2) for every sufficiently large $m$ and arbitrarily large $n$, even with the smaller right sides stated there. Indeed the exponential in the first line is at most $\exp(-c e^{m/4})$ at the specified length, and in the second at most $\exp(-c e^{m/5})$ at the specified radius.

## A bound at one scale chosen within the band

The exponent $3$ in the length fraction is optional. In each sufficiently large band with $h=e^{-m}$ let $`t_m`$ be any positive number with $`t_m/h^2\to0`$. A lower bound

~~~math
     X_{\lfloor nt_m\rfloor}/n\ge e^{-b_m},
        \qquad b_m=o\big((h^2/t_m)^{1/4}\big)
~~~

through all sufficiently large widths on arbitrarily large bands suffices by (3), and likewise an Abel lower bound $`P_n(e^{-1/(nt_m)})/n^2\ge e^{-b_m}`$ with exponent $1/5$ in the little-oh condition. For example one can prescribe **any** finite polynomial exponent $`D_m>0`$ in each band. If $`X_{\lfloor nt\rfloor}/n\ge t^{D_m}`$ for arbitrarily small positive $t$ in that band, for every sufficiently large width depending on $m,t$, then the first test applies on choosing $`t=t_m`$ sufficiently small. This implication needs such a property on arbitrarily large bands.

There is also a version dispensing with the specific fractions. If failure holds, then in every sufficiently large band and for every fixed $C'>1$ one can force

~~~math
                    1+X_j>C'(1+X_{\lfloor j/2\rfloor})
~~~

with **both** $j$ and $`X_j`$ at least $`\epsilon_{m,C'} n`$ for some $`\epsilon_{m,C'}>0`$ at arbitrarily large widths. Indeed the [counting lower bound](how-much-of-one-coordinate-can-zero-relations-capture.md#a-positive-lower-bound-for-the-same-experiment) gives $`X_{j_1}\ge(4/5)j_1`$ at $`j_1=\lceil4ns/(1+A)\rceil`$ for large $m,n$. Halve the length, rounding down, $L$ times. For fixed $m,L$ the last length divided by $n$ is between two positive multiples depending on $m$ of $2^{-L}$. The first line of (3) applies there for a suitably small fixed $\delta$ and $L$ large. It gives an upper bound $`C\exp(-c_m 2^{L/4})`$ for the last normalized value. Choose $L$ large enough that this is smaller than half the lower bound at the start times $(C')^{-L}$. Take $n$ sufficiently large to absorb the added ones. The first violating step occurs within these $L$ halvings, and all preceding comparisons give the claimed positive linear lower bound there.

## What a positive result must cover

If there is even one nonzero signed relation of span at most $n/2$ with each side of size at most a fixed $k$, the [two-translate lower bound](the-exact-sparse-exponent-is-the-larger-side.md#swapping-two-translates-preserves-the-length) gives $`X_j\gg_k n(j/n)^k`$ at **every fixed positive density** for large widths, including in the prime cycle itself. If a bounded side size depending on $m$ sufficed across a band, we could use the freely chosen scale in the preceding section. The difficulty is obtaining any suitable lower bound when all the short relations are absent. The contour estimate gives the opposite inequality there.
