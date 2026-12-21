# An exact limit for the best single shift at each size

## Maximizing a finite ratio

Use an $n=N^3$-bit prime $p$ and $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$. Fix an integer $j\ge150$. For $u\ge1$ put

~~~math
             M=100n,\qquad A=\lceil \exp(100uN^2)\rceil,\qquad
             c=\frac{\ln 2}{100}.
~~~

Write $s$ for the log number of binary sums of $x^i$ for $`0\le i<N`$, and $W$ for the log number of binary sums of $(A+i)^{j-1}x^i$ for $`0\le i<M`$. The factor 100 in the long word puts the ceiling $\ln p/M$ inside the range of the exact support theorem for powers. Put

~~~math
     b_j(N,u)=\max\left(\frac12,\ \max_{p,x}\frac{N W}{j M s}\right).
~~~

The floor at $1/2$ lets us ignore inputs with $s/N\ge 2c/j$. They cannot give a larger value even if all residues of the field occur in the long sum.

For each nontorsion algebraic unit $\alpha$ let $d$ be its degree, $H=\ln M(\alpha)$ its log Mahler measure, and $`S_m`$ the log number of distinct binary sums of $1,\alpha,\ldots,\alpha^{m-1}$. In particular $M(\alpha)$ denotes measure and $M$ without argument denotes length.

**Theorem.** For each fixed $u\ge1$ the limit of $`b_j(N,u)`$ exists and is

~~~math
 \boxed{\displaystyle
   b_j(u)=\max\left\{\frac12,
    \sup_{\alpha,m:\ S_m/m<2c/j}
      \frac{\min\{cm,\ mH+(j-1)\min(mH,du)\}}{jS_m}\right\}.}        \tag{1}
~~~

Use just the floor for an empty supremum. All binary counts on the right are ordinary unweighted counts. The limit is unchanged after discarding any vanishing fraction of the primes at each length. In fact each strict lower bound above the floor and below the limit holds at a positive proportion of the primes at every sufficiently large length.

Writing $`h_*=\inf_\alpha H`$, with division by zero interpreted as infinity, we get

~~~math
         \lim_{u\to\infty}b_j(u)
           =\max\left(\frac12,\min\left(1,\frac{c}{j h_*}\right)\right).
                                                                         \tag{2}
~~~

Thus a strict bound below one on this limit for a single $j$ would settle uniform growth. The approach to this limit has a quantitative restriction proved below.

## Upper bound by a single short word

At a finite input with ratio above $1/2$, $`t=s/N<2c/j`$. For all sufficiently large $N$, apply the [short lift (6)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#the-strict-inequality-at-every-finite-input) at this prime to obtain a unit with $`S_N=s`$, $H\le t$ and $d\ln2\le s$. In particular $`jH<2c<1/50`$. The [single-shift estimate (1)](the-joint-support-of-several-scalar-shifts.md#how-the-information-in-different-shifts-adds) over the integers gives the following upper bound over the field,

~~~math
             W\le MH+(j-1)\min(MH,d\ln A)+O(dj^2\ln(2M)).
~~~

There is also the bound $`W\le\ln p<Mc`$. Since $\ln A=Mu/N+O(1)$, the ratio is at most the term of (1) with $m=N$, up to $O(j(\ln N)/N^2)$. The error is independent of $u$. This proves the upper bound on the upper limit.

## Attaining each term at all large lengths

Fix $\alpha,m$ in (1), let $P$ be its minimal polynomial and put $`t=S_m/m`$. The [small ordinary count argument](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives $H\le t$. In fact it first gives $`H<1/50`$ and then the volume estimate applies. Thus $`jH<1/50`$.

Take four distinct primes $b\sim N/m$. The prime number theorem permits these choices for each large $N$. Then $P(T^b)$ is irreducible by the [repetition argument](recovering-the-collision-radius-at-the-full-prime-width.md#repeating-an-integer-table-before-reduction). A root $\beta$ has degree $D=bd$ and log measure $H$. By the [degree-one prime count](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction), a positive proportion of the $n$-bit primes have a root $y$ of $P$ in the order interval. We have $`2H<1`$. Discard primes one modulo all four choices of $b$. Their number is $`O_m(2^n/N^4+1)=o(2^n/n)`$. At each remaining prime choose $b$ coprime to $p-1$ and take $x^b=y$, preserving the order.

The short support at $x$ is identical in size to that at $\beta$. Any nonzero short difference there has log absolute norm at most $NH+D\ln N=o(n)$ and so survives reduction. Over $\mathbb Q(\alpha)$, the powers $1,\beta,\ldots,\beta^{b-1}$ are independent, choosing $\beta^b=\alpha$. Splitting the exponents into residues modulo $b$ gives $b$ independent ordinary sets of sums. All but $o(b)$ have length $m$, and all lengths differ from $m$ by at most one. Therefore $`s/N\to S_m/m`$.

Let $L$ count the distinct long weighted sums at $\beta$. The single-shift estimate gives

~~~math
        \frac{\ln L}M
           =H+(j-1)\min\left(H,\frac{D\ln A}M\right)
                      +O\left(\frac{Dj^2\ln(2M)}M\right)
           \longrightarrow H+(j-1)\min(H,du/m).                      \tag{3}
~~~

It remains to reduce this count, including when $L$ is larger than $p$.

For each of the four choices separately, select one binary representative per distinct value. The difference of any two selected values has nonzero norm with log absolute value at most

~~~math
              MH+D\big(\ln M+(j-1)\ln(A+M)\big)=O_{\alpha,m,j,u}(n).
~~~

Consequently each pair can agree after reduction at only $`O_{\alpha,m,j,u}(1)`$ primes of $n$ bits, even allowing any root of $P(T^b)$. Count all ordered pairs of representatives whose difference norm is divisible by $p$, including the diagonal. The mean over all $n$-bit primes is at most $`L+O_{\alpha,m,j,u}(n L^2/2^n)`$. Outside an $o(1)$ fraction, this bound holds with an extra factor $n$, simultaneously for all four choices by Markov's inequality. At each retained prime Cauchy–Schwarz on the fibers of the selected representatives shows

~~~math
                  W\ge\min(\ln L,n\ln2)-O_{\alpha,m,j,u}(\ln n).
~~~

This argument loses subexponential factors even at the crossing $L\asymp p$. It needs no injectivity assumption. Together with (3) it proves the lower bound in (1).

Every entry in (1) is at most $\min(1,c/(jH))$ by $`S_m\ge mH`$. Conversely for fixed $\alpha$ with $`H<2c/j`$, we have $`S_m/m\to H`$ by the volume lower bound and packing at the conjugates. First let $u$ tend to infinity for a fixed admissible $m$, then take $m$ arbitrarily large. This gives $\min(1,c/(jH))$. Taking the supremum and including the floor proves (2).

## A loss of order at least the reciprocal shift parameter

For all sufficiently large $j$ and $u\ge1$,

~~~math
             \boxed{\displaystyle
           1-b_j(u)\gg\min\left(1,\frac{j^{1/3}\ln j}{u}\right).}      \tag{4}
~~~

Indeed an entry above the floor in (1) has $`t=S_m/m<2c/j`$ and $`d u\gg S_m`$ by its numerator and $`mH\le S_m`$. The [degree cost (3)](the-degree-forced-by-a-small-gap-at-one-half.md#retaining-the-additive-cost-of-the-degree) applies to the ordinary algebraic support at $m$ since it uses only $H\le t$ and $`d\ln2\le S_m`$ in that model. The latter follows from $`t<\ln2`$ and independence of the first $d$ powers. Thus

~~~math
      1-\frac{\min\{cm,\ mH+(j-1)\min(mH,du)\}}{jS_m}
            \ge \frac{S_m-mH}{S_m}
            \gg\frac{t^{-1/3}\ln(1/t)}{u}.
~~~

This proves (4).

In the other direction take any fixed $\alpha$ with $H\le c/j$, and let $r$ of its $d$ conjugates have modulus exactly one, counting both members of each nonreal pair. Then

~~~math
      \boxed{\displaystyle
       \limsup_{u\to\infty}\frac{u}{\ln u}\big(1-b_j(u)\big)
                                  \le \frac r d < 1.}                 \tag{5}
~~~

In fact $`S_m\le mH+r\ln m+O_\alpha(1)`$. For each conjugate off the unit circle the geometric sum bound loses only a fixed constant beyond the expanding modulus to power $m$. Each neutral coordinate costs $\ln m$ in [norm packing](the-joint-support-of-several-scalar-shifts.md#an-integer-matrix-on-the-coefficients). Choose $m=\lfloor d u/H\rfloor$. Then $mH\le du$, the numerator in (1) is $jmH$ and $`S_m/m\to H`$. This proves (5). At least two conjugates of a nontorsion unit lie off the unit circle.

Therefore under failure of uniform growth, for each sufficiently large fixed $j$,

~~~math
               \lim_{u\to\infty}
                 \frac{\ln(1/(1-b_j(u)))}{\ln u}=1 .
~~~

Under growth the same limit is zero for every sufficiently large $j$, since $`h_*>0`$ then. For the latter implication, arbitrarily small positive log measures would contradict growth by (1)–(2), since growth bounds $s/N$ below uniformly by splitting the $n$-bit word into blocks of length $N$. Conversely the [ordinary collision estimate](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) gives $`h_*=0`$ if growth fails.

## A single sequence using just finite counts

Neither taking a supremum over algebraic units nor a second limit is necessary for a sufficient test. Set $u=\sqrt N$ in the prime calculation. It suffices to find **one** fixed $j\ge150$ with

~~~math
         \boxed{\displaystyle
                \limsup_{N\to\infty}
                 \frac{2\sqrt N}{\ln N}\big(1-b_j(N,\sqrt N)\big)
                          \ge1.}                                    \tag{6}
~~~

If growth holds, every sufficiently large $j$ gives $`b_j(N,\sqrt N)=1/2`$ eventually. If growth fails, (5) still holds for the single sequence in (6) with any fixed unit satisfying $H\le c/j$.

To verify the last assertion, repeat the proof of (3) with eight primes $b$ just **above** $HN/(du)$, with $b\sim HN/(du)$. Since $`b\asymp_\alpha\sqrt N`$, the product is $`\gg_\alpha N^4`$. We have $D\ln A/M\ge H$. The scalar result gives $`\ln L/M=jH+O_{\alpha,j}(\sqrt N\ln N/M)`$. Each nonzero difference still has log absolute norm $`O_{\alpha,j}(n)`$, since $`D=O_\alpha(\sqrt N)`$ and $\ln A=O(N^{5/2})$. The same averaging argument over the eight choices gives $W/M\ge jH-o(1/u)$, since $jH\le c$. The short word splits into $b$ words of lengths $\lfloor N/b\rfloor$ and $\lceil N/b\rceil$, so

~~~math
        s\le NH+rb\ln(2N/b)+O_\alpha(b),
        \qquad \frac b{NH}\sim\frac1{d u}.
~~~

Consequently the limsup in (6) is at most $`r/d<1`$, even after discarding any vanishing fraction of the primes. This proves the test.

The estimate proved in the direction of (6) gives a positive constant times $j^{1/3}\ln j/\sqrt N$ for $`1-b_j(N,\sqrt N)`$ at sufficiently large fixed $j$. Indeed the finite upper bound by (1) has error $O(j\ln N/N^2)$ independent of $u$, so (4) applies with a negligible error. The additional factor of $\ln N$ at fixed order in (6) is still missing.
