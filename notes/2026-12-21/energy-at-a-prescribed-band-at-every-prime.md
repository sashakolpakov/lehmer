# Energy at a prescribed band at every prime

## The saving at the original multiplier

Let $p$ be an $n$-bit prime and $x$ of multiplicative order at least $n$ modulo $p$. Fix $0<s<\beta<1$. Put

~~~math
    T(u)=\sum_{i=0}^{n-1}e^{2\pi\mathrm i u x^i/p},\qquad
    A=\{u\bmod p:sn\le |T(u)|\le\beta n\},\qquad
    g=\frac1n\ln\frac p{|A|}.
~~~

One can use real parts instead of moduli or omit the upper cutoff. Assume $A\ne\varnothing$. Write $\mathcal E(A)$ for its number of ordered additive quadruples.

There are positive constants $\delta,c$ depending only on the band such that at all sufficiently large primes, if $g\le\delta$, then

~~~math
 \boxed{\displaystyle
     \ln\frac{|A|^3}{\mathcal E(A)}\ge c\frac{ng^2}{\ln(2n)}.}          \tag{1}
~~~

The threshold $s$ is fixed in advance. There is no condition on the degree of a lift. The earlier [bound on large subsets](additive-energy-on-every-large-subset-of-an-exponential-sum-band.md#an-upper-bound-at-the-original-prime) depends on $g$ alone and can also be used. The [threshold selection argument](an-energy-saving-linear-in-the-bit-length-at-a-selected-band.md#a-finite-bound-from-two-tail-probabilities) gives a quadratic bound without this logarithmic loss at a selected threshold under its two tail hypotheses.

In terms of $M=p/|A|$ and $w_v=|\mathbb E_{u\in A}e^{2\pi\mathrm i uv/p}|^2$ this proves at the original prime

~~~math
     \#\{v:w_v\ge M^{-a}\}\le M^{1-a},
              \qquad a=\frac{cg}{3\ln(2n)} .                         \tag{2}
~~~

Indeed $\sum_v w_v^2=M\mathcal E(A)/|A|^3$. At $s=1/4$ and $\beta=1/3$ the [remaining spectral estimate](an-abel-limit-and-a-square-root-law-for-the-spectrum-of-a-band.md#a-finite-test-on-the-second-fourier-transform) requires a fixed $a>0$, even if one restricts to order greater than $p^{1/3}$.

## The degree bound under failure of the estimate

If (1) fails, take a sequence with $n\to\infty$, $g\to0$ and

~~~math
         R=\ln(|A|^3/\mathcal E(A))=o(ng^2/\ln(2n)).
~~~

Here $g>0$ for large $n$ by the second moment of $T$. Apply the [inverse statement (2)](additive-energy-on-every-large-subset-of-an-exponential-sum-band.md#an-upper-bound-at-the-original-prime) to $A$ itself. Indeed $|A|=p^{1-o(1)}$. This gives a nontorsion algebraic unit $\theta$ reducing to the given $x$, with

~~~math
         d=\deg\theta\ll_s 1+R,\qquad
         H=\ln M(\theta)\le (1+o(1))g/s.
~~~

Here $M(\theta)$ means Mahler measure. As $H\to0$, the degree tends to infinity by finiteness at bounded degree. Thus $R\to\infty$ and

~~~math
                      L=d\ln(2n)=o(ng^2).                            \tag{3}
~~~

We first show $H\ge g-o(g)$. This matters because a lower bound on $nH$ relative to $L$ is needed for the [single-prime comparison](a-single-prime-error-for-band-persistence-and-the-return-index.md#bounds-before-the-prime-limit).

## A translate of a small box inside the band

Use the character torus of $O=\mathbb Z[\theta]$ in real embedding coordinates modulo its trace dual. The [prime-grid rounding](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error) works here from $H=o(1)$ and $L=o(n)$ alone. In fact the scaled dual minimum for span $2n$ is at least $(p e^{-2nH})^{1/d}$, which exceeds every fixed power of $n$ by (3). Thus Haar points round to uniform prime frequencies with errors $o(1)$ in the normalized complex average.

The corresponding complex average on the torus equals one at the identity and has mean square $1/n$ by orthogonality. By connectedness there is a point at which its modulus equals $(s+\beta)/2$. For a real-part band apply the same argument to the real part. In the absence of an upper cutoff one can use any fixed intermediate value above $s$.

In each real coordinate of each embedding take a box about zero of half-width

~~~math
                \frac{\epsilon}{d\max(1,|\sigma\theta|^n)} .
~~~

The absolute trace against each of $1,\theta,\ldots,\theta^{n-1}$ is $O(\epsilon)$ there, with an absolute constant. Thus for small fixed $\epsilon$ the translate by the chosen torus point still rounds into the band. The box projects injectively since a difference in the period lattice would pair integrally with these powers, with absolute values below one. The first $d$ already span, since $d<n$ by (3). Its Euclidean volume is $(2\epsilon/d)^d e^{-nH}$. The covolume of the trace dual is at most one. Indeed the embedding matrix of the power basis has determinant of modulus $`2^{-r_2}\sqrt{|\mathrm{disc}\,O|}`$ with $r_2$ the number of complex pairs, and the absolute determinant of the trace pairing in these coordinates is $4^{r_2}$. Thus the box has Haar probability at least $\exp(-nH-O_{s,\beta}(L))$.

This proves $ng\le nH+O_{s,\beta}(L)$ and hence $H\asymp_s g$. In particular $L=o(nH^2)$, so (1) of the single-prime comparison gives

~~~math
                        ng=nI(s)+O_{s,\beta}(L).                      \tag{4}
~~~

For a tail or the real-part convention the same comparison follows directly from its proof by keeping just the required constraints.

## The four readings

Use three independent Haar points and take the negative sum for the fourth, in additive notation. Round the free points independently. For the four complex averages the unnormalized error is $O(1)$ by the grid bound. For coefficient $t\ge0$ on each real sum, the log integral on the torus is at most $nQ_4(t)$ at every length. Indeed the integral is supermultiplicative by the positive Fourier series, retaining products of constant terms on consecutive pieces and using that multiplication by $\theta$ preserves Haar. Here $Q_4$ is the [joint pressure with coefficient per row](many-summands-and-homoclinic-characters.md#the-fourier-moment-for-the-cost).

Take a phase mesh of spacing $1/n$ in each row, drop the rotations from the exponential by Fourier positivity and apply Markov. Using $Q_4(t)\ge4t-3H$ bounds the optimizing parameter by $O_s(H)$. Consequently

~~~math
     \ln(\mathcal E(A)/p^3)
          \le -n\sup_{t\ge0}(4st-Q_4(t))+O_s(\ln(2n))
          =-n(3I(s)+J_4(s))+O_s(\ln(2n)).
~~~

The [fixed-unit lower estimate](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#the-finite-sets-and-their-limiting-rates) gives $J_4(s)\gg_s H^2$ independently of the unit at small $H$. Combining with (4),

~~~math
                 R\ge nJ_4(s)-O_{s,\beta}(L)\gg_{s,\beta} ng^2,
~~~

contradicting the choice of sequence. This proves (1). The logarithm in the denominator is used only to make (3) follow from an assumed failure.

## Retaining a smaller part of the band

The same argument gives a stronger uniform assertion for subsets. There are constants $c',\delta'>0$ depending only on the band such that whenever $g\le\delta'$ and $p$ is sufficiently large,

~~~math
 \boxed{\quad
   \ln\frac{|A|}{|B|}+\ln(2n)\ln\frac{|B|^3}{\mathcal E(B)}
                         \ge c' n g^2\qquad(\varnothing\ne B\subseteq A).
      \quad}                                                         \tag{5}
~~~

Indeed if the left side is $o(ng^2)$ on a sequence with $g\to0$, then $|B|=p^{1-o(1)}$. The same inverse statement gives $d\ll_s 1+\ln(|B|^3/\mathcal E(B))$ while retaining the bound on $H$ from the **whole** band. Thus (3) and (4) hold again and the four-reading argument gives $R\gg_{s,\beta} ng^2$. But

~~~math
              R\le3\ln(|A|/|B|)+\ln(|B|^3/\mathcal E(B))
~~~

by inclusion of the quadruples, a contradiction. This allows a loss of $c' ng^2/2$ in the log size of the set while preserving a saving of at least $c'ng^2/(2\ln(2n))$ on its energy.

## An alternative for the entire tail

There is also a conclusion even for subsets far smaller than those in (5). Put $`\mathcal T=\{u:|T(u)|\ge sn\}`$ and $R(B)=\ln(|B|^3/\mathcal E(B))$. For sufficiently small fixed $\delta_s>0$,

~~~math
  R(A)+\ln(2n)
       \min_{\substack{B\subseteq\mathcal T\\ |B|\ge p^{1-\delta_s}}}
              R(B)\gg_{s,\beta} ng^2 .                               \tag{6}
~~~

As before $g$ is computed on the prescribed band and is sufficiently small. The minimum is nonempty since the tail contains the band. If the estimate fails with $g\to0$, apply the inverse statement to the tail and a minimizer. The tail cost is at most $g$, so the same upper bound on $H$ holds. The minimizing set gives (3). The box and four-reading arguments apply to $A$, yielding $R(A)\gg_{s,\beta} ng^2$, a contradiction.

Thus either the band already has a saving of order $ng^2$ or **every** subset of the tail of size at least $p^{1-\delta_s}$ has a saving of order $ng^2/\ln(2n)$. This does not by itself remove the logarithm in (1).

## An exponent depending only on the bit length

The [lower estimate for the band cost](an-energy-saving-linear-in-the-bit-length-at-a-selected-band.md#a-finite-bound-from-two-tail-probabilities) gives $g\gg_s(\ln\ln n/\ln n)^3$ by averaging over translates of positions with distinct binary sums. The proof there applies at any fixed positive threshold $s$, and passing from the tail to the band can only increase $g$. Thus in the same range $g\le\delta$ as in (1),

~~~math
       \frac{\mathcal E(A)}{|A|^3}
          \le \exp\left(-c''n\frac{(\ln\ln n)^6}{(\ln n)^7}\right).
~~~

In (2) one can use the explicit form $a=c_3(\ln\ln n)^3/(\ln n)^4$ for some sufficiently small constant $c_3>0$ depending only on the band. Decreasing $a$ shrinks the counted set and increases the allowed size.
