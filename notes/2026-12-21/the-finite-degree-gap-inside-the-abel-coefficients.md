# The finite degree gap inside the Abel coefficients

## At one digit size

Use the [integer coefficients of the trajectory series](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-generating-function-with-a-bounded-boundary-case). At integer $k\ge2$, put $B=2^k$ and use all primes of bit length $k^4$, all $1\le m\le k$, and all $x$ of order at least $k^3$ such that the first $m$ powers have unique readings for digits $0,\ldots,4B^2-1$. With $D$ the readings of signed words of length $m$ with digits of magnitude below $B$, put

~~~math
      W_r=\bigcap_{j=0}^r x^{-j}D,\qquad
      a_c(k)=\max_{m,p,x}\left\lceil |W_{cmk}|^{1/m}\right\rceil .
~~~

An empty maximum is one. Let $h_k$ be the minimum log Mahler measure among nontorsion algebraic units of degree at most $k$.

**Theorem.** Uniformly for all sufficiently large $k$ and **all positive integers** $c$,

~~~math
  \boxed{\displaystyle
    k(\ln 2-ch_k)_+-O(\sqrt k\ln k)
       \ \le\ \ln a_c(k)
       \ \le\ k(\ln 2-ch_k)_++\ln 513 .}                               \tag{1}
~~~

There is one input realizing the lower estimate simultaneously for all $c$. For $c=1$ every maximizing input has an irreducible monic unit transition polynomial $P$ of degree $m$ with

~~~math
             h_k\le H:=\ln M(P)\le h_k+O((\ln k)/\sqrt k).            \tag{2}
~~~

At **each** of those same inputs, put $N=mk$ and let $Z$ be the sum of independent fair multiples by zero or one of $1,x,\ldots,x^{N-1}$ modulo $p$. Then

~~~math
  \boxed{\displaystyle
       \Phi_{\pi^2/2}(h_k)
       \le -\frac1N\ln\max_y\Pr(Z=y)
       \le \frac{\ln|\mathop{\mathrm{supp}}Z|}{N}
       \le h_k+O((\ln k)/\sqrt k),}                                  \tag{3}
~~~

where $`0\le h-\Phi_{\pi^2/2}(h)\ll\sqrt h\,e^{-\pi^2/(16h)}`$ as $h\downarrow0$. Thus if the gap fails, all the ordinary binary rates in (3), including the Shannon and collision rates between them, are asymptotic to the positive finite minimum $h_k$ at every maximizing multiplier.

## The local estimates

In the [upper bound for whole trajectories](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#paying-for-every-expanding-root-and-for-denominators), replace $`H_*`$ by $h_k$. The irreducible factor used there has degree at most $m\le k$ and nonunits have log measure at least $\ln2>h_k$. The proof gives

~~~math
             |W_{cmk}|^{1/m}\le512\exp(k(\ln 2-ch_k)_+).
~~~

The ceiling gives the upper bound in (1).

For the lower bound, choose a unit realizing $h_k$ and of least possible degree $m$ among ties. Existence follows from the coefficient bounds at bounded degree and measure. We have $h_k<0.35$ for $k\ge3$ by the real root of $X^3-X-1$. The [prime and norm argument](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#lower-bounds-and-the-fixed-dimension-alternative) gives an eligible prime and multiplier for this very unit, without enlarging the degree. Apply the [integral interpolation estimate (6)](the-same-residues-at-every-time-through-a-quadratic-length.md#a-common-set-of-integral-starting-points) using $m$ digits for the degree $m$ power basis. All representatives in that argument have degree below $m$, so no additional position is needed. Distinct starting words reduce distinctly by the enlarged box assumption. We obtain

~~~math
          \frac1m\ln |W_r|
           \ge \ln B-(r/m)h_k-O(\sqrt m\ln(2m)).
~~~

This proves (1) using the zero residue as well. The interpolation cost is independent of the duration, and the prime and multiplier were chosen before $r$.

In fact any nonzero trajectory of length at least $m$ in this list forces an **irreducible** transition. Let $Q$ be the [primitive transition polynomial](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-unique-rational-transition). A nonzero move has coefficient magnitudes below $2B$, so $M(Q)\le2B\sqrt{m+1}$ by Jensen and Parseval. If $Q$ were reducible, an irreducible factor vanishing at $x$ would have degree $d\le m-1$. Every coefficient of this factor has magnitude at most

~~~math
     2B\sqrt{m+1}\binom{d}{\lfloor d/2\rfloor}
         \le 2B\sqrt{m+1}\frac{2^{m-1}}{\sqrt m}
         <4B^2 .
~~~

Here $\binom{d}{\lfloor d/2\rfloor}\le 2^d/\sqrt{d+1}$ follows by induction on the even indices and comparison with the next even index. We used $m\le k$. The factor gives a forbidden relation, proving the claim.

At a maximizing input for $c=1$ the lower bound in (1) grows linearly in $k$ in the logarithm. The upper argument now uses $\min(\ln M(Q),\ln2)$ directly. Hence $Q$ is eventually a unit polynomial, since otherwise the bound would be constant. Normalize its sign to obtain $P$. Comparison with (1) proves (2).

For (3) let $\alpha$ be a root of $P$. Every equality of binary readings lifts to $\alpha$ since a nonzero difference polynomial $f$ of degree below $N$ with $f(\alpha)\ne0$ would give

~~~math
                0<|N_{\mathbb Q(\alpha)/\mathbb Q}f(\alpha)|
                        \le N^m e^{NH}\lt p.
~~~

Conversely every equality at $\alpha$ reduces modulo $p$ by monic division. Apply the [truncated Gaussian inequality (4)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber), where

~~~math
       \Phi_b(v)=\ln\frac{J(b/(e^{2v}-1))}
                                {J(b/(e^{2v}-1)+b)},
         \qquad J(t)=\int_{-1/2}^{1/2} e^{-tu^2}\,du .
~~~

Monotonicity and the truncation estimate there give the left side of (3). For the other side use the [same-input tradeoff (1)](trading-long-runs-for-ordinary-binary-subset-sums.md#the-two-counts-on-the-same-input) at $u=k$. The ceiling changes $\ln |W_{mk}|^{1/m}$ by at most $\ln2$. The lower bound in (1) therefore gives the asserted upper bound on the ordinary support. Finally the [degree-dependent bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) gives $h_k\gg(\ln\ln k/\ln k)^3$, so the additive upper error is $o(h_k)$.
