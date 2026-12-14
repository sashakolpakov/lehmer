# Recovering every subset with random permutations of the same powers

Let $p$ be a prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$, and $x\in\mathbb F_p^\times$ have order at least $n$. For a binary word $w$ of length $a$, one reading is $\sum_i w_i x^{\pi(i)}$ modulo $p$, where $\pi$ permutes the original exponents. Choose the permutations independently and uniformly before seeing the word.

At every sufficiently large eligible input with a binary collision, the signed relations of the list agree exactly with those of $1,\alpha,\ldots,\alpha^{a-1}$ for a nontorsion algebraic unit of degree $d<a$. Write $H=\ln M(\alpha)$. With no collision, any one reading distinguishes every word. [Exact lift of all binary equalities](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

* If $H\ge (\ln2)/5$, **eight** readings distinguish every binary word with probability tending to one, uniformly as $a\to\infty$. The analytic estimate below first gives thirteen. Retaining both Fourier frequencies gives eight. [Eight-reading proof and exact certificate](eight-random-permutations-of-one-prime-power-list.md)
* Along any sequence of eligible lifts with $H\to0$, fix $\epsilon>0$. Using $\lceil(\ln3+\epsilon)/H\rceil$ readings distinguishes every word with probability tending to one. Using $\lceil(\ln2+\epsilon)/H\rceil$ readings leaves an expected fraction $o(1)$ of words sharing a transcript with another word.
* The existence of one fixed number of independent random readings for which the **expected number of surviving nonzero signed differences** tends uniformly to zero is equivalent to the original uniform exponential-growth problem. The expectation is an explicit sum of counts at zero in the original prime group.

These statements use all expanding conjugates through their total logarithmic measure. The absolute bound on the number of readings for the entire family remains open.

## Counting the differences that survive

A signed difference is a word $u$ in the three symbols $-1,0,1$. Its type $\tau$ records the three counts $n_j$. Write $T=a!/\prod_j n_j!$ and let $P_\tau$ be the fraction of the $T$ signed words with sum zero for the original list. Each permutation of a given word is uniform in its type. Thus the expected number of surviving nonzero differences after $k$ readings is exactly

```math
                \sum_{\tau\ne\tau_0} T P_\tau^k,
```

where $\tau_0$ consists entirely of zeros. A difference with $z=n_0$ zeros comes from $2^z$ ordered binary pairs. The expected fraction of binary words having a competitor is therefore at most the same sum with each term multiplied by $2^{z-a}$. Over all types the sums of the two counting weights are respectively $3^a$ and $2^a$. Both nonzero constant types have $P_\tau=0$ because the sum of all powers is nonzero when the order exceeds $a$.

For example, take $x=2^{86}+17$ and $p=x^3-x-1$, with $a=8$. One reading has 74 nonzero signed returns. With two random readings the expectation is $1457/840<2$, so two readings suffice. Indeed the number of surviving differences is even by pairing $u$ with $-u$. One explicit choice takes the identity and the exponents $(0,1,2,4,3,6,7,5)$. Their 256 transcripts are distinct. These finite numbers follow by enumerating the $3^8$ signed words in the expectation above. [Prime, order and the count on one type](one-central-johnson-shell-on-the-original-prime-power-list.md#an-exact-count-on-eight-original-positions)

## Types close to constant

Put $s=a-\max n_j$, $\theta=s/a$, let $D$ be the maximum number of dissociated positions, and put $\rho=D/(2a-1)$. For every nonconstant type and any target in the prime group its fraction of representations is at most

```math
 8(s+1)^2
 \left[e(1+1/\rho)(1-\theta)^{2(1-\theta)/\theta}\theta\right]^{s/2}.
 \tag{1}
```

Subtract the majority digit from all sites. The two other digits become nonzero scalars $d_1,d_2$ of absolute value at most two with counts $b,c$, where $b+c=s$. The subtraction translates the target. For any such scalar $d$, any phase $\phi$, and a uniform character $\chi$ of the additive prime group,

```math
 \mathbb E_\chi\exp\!\left(t\sum_i\Re(e^{i\phi}\chi(d x^i))\right)
          \le \exp(at^2/(2\rho)).
```

Indeed, the $2a-1$ clipped translates of a dissociated mask of size $D$ cover each site exactly $D$ times. Each translate stays dissociated after a common nonzero dilation. Apply Hölder across translates and use $e^{ty}\le\cosh t+y\sinh t$ for $-1\le y\le1$ within each translate. The product of the normalized linear factors has mean one by character orthogonality and dissociation. Finally use $\cosh t\le e^{t^2/2}$. [Shifted-mask inequality](the-arithmetic-entropy-bound-for-balanced-labels-on-one-prime-power-list.md#a-finite-group-lower-bound-in-terms-of-dissociation)

The count at a translated target $v$ is the coefficient of $Z^b W^c$ in

```math
 \mathbb E_\chi\overline{\chi(v)}
       \prod_i(1+Z\chi(d_1x^i)+W\chi(d_2x^i)).
```

On circles of radii $r_1,r_2$, write $R=r_1+r_2$ and use $|1+u|\le\exp(\Re u+|u|^2/2)$. Hölder with weights $r_j/R$ and the preceding exponential estimate bound the coefficient by $r_1^{-b}r_2^{-c}\exp(a(1+1/\rho)R^2/2)$. Take $r_1:r_2=b:c$ and $R^2=s/[a(1+1/\rho)]$, using a limit if a count is zero. With binary entropy $h(t)=-t\ln t-(1-t)\ln(1-t)$, this gives a count at most $\exp(sh(b/s))[ea(1+1/\rho)/s]^{s/2}$.

The type size is $\binom as\binom sb\ge\exp(ah(\theta)+sh(b/s))/[8(s+1)^2]$. For the first binomial the law with mean $s$ has a mode at $s$ and variance at most $s$. Chebyshev puts at least three quarters of the mass within $2\sqrt{s}$ of that mode. The second binomial puts at least $1/(s+1)$ at its integer-mean mode. Dividing gives (1).

## A bound using all conjugates

Write $p_j=n_j/a$ and $\Theta(t)=\sum_{m\in\mathbb Z}e^{-tm^2}$. For every positive integer $r$ and every $0<g\le8\sum_{i<j}p_i p_j$,

```math
 P_\tau\le (a+1)^3 e^{-aJ},\qquad
 J=\frac1r\ln\frac{\Theta(t)}{\Theta(te^{2rH})},\qquad
 t=\frac{\pi^2}{gr}.
 \tag{2}
```

Choose the digits independently with probabilities $p_j$ and condition on their exact counts. Their count vector is a multinomial mode since it equals the integer mean, hence has probability at least $(a+1)^{-3}$. At zero the ternary equalities lift exactly, so it suffices to bound the native iid zero probability. On the character torus of the additive lattice $\mathbb Z[\alpha]$ write $y_i$ for the phase of $\alpha^i$ modulo one. At a single phase $y$ the squared modulus of the characteristic function is

```math
 1-4\sum_{j\lt l} p_jp_l\sin^2(\pi(j-l)y).
```

Using $`|\sin(\pi y)|\ge2\|y\|`$ bounds the modulus by $`\exp(-8\sum_{j<l}p_jp_l\|(j-l)y\|^2)`$, with distance to the nearest integer. Multiply over sites and use Hölder across digit pairs with weights proportional to $p_jp_l$. Multiplication by $j-l$ preserves joint Haar measure on the character torus, so the integral is at most $`\int\exp(-g\sum_i\|y_i\|^2)`$. In particular $g=8\theta(1-\theta)$ is always allowed.

Choose $e$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^{re})]$ by iterating $k\mapsto r[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$ from $k=r$. Successive terms divide one another and are at most $rd$. The stride $re$ decomposes the sites into $r$ groups of $e$ independent progressions. Hölder over the groups raises the exponent from $g$ to $gr$. On each progression the normalized wrapped Gaussian majorizes $`\exp(-gr\|y\|^2)`$ and has Fourier coefficients $e^{-tm^2}/\Theta(t)$. The reflected-polynomial Gaussian estimate at $\beta=\alpha^{re}$, with $M(\beta)=e^{rH}$, bounds the integral for a progression of length $l$ by $[\Theta(te^{2rH})/\Theta(t)]^l$. Independence within groups and the Hölder power $1/r$ give (2). [Proof of the progression estimate and Poisson majorant](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

## Thirteen readings at a fixed measure

Let $H\ge(\ln2)/5$. The dissociated-mask estimate gives $D>31a/1000$, hence $\rho\ge31/2000$. For $0<\theta\le1/65$, use $T\le(2e/\theta)^s$ and (1). The resulting bound for $TP_\tau^{13}$ is $8^{13}(s+1)^{26}F(\theta)^s$, where

```math
 F(\theta)=\frac{2e}{\theta}
 \left[e(1+2000/31)e^{-128/65}\theta\right]^{13/2}.
```

Here $\ln(1-\theta)\le-\theta$. The function increases and $F(1/65)<0.69$. For fixed $s$ the bound tends to zero. There are at most $3(s+1)$ types at that $s$, and the geometric tail dominates the polynomial, so their total tends to zero uniformly. [Dissociated fraction at this measure](a-logarithmic-modulus-and-one-finite-test-in-each-factorial-degree.md#what-the-constant-five-would-give-at-the-original-prime)

For $1/65\le\theta\le1/4$, take $g=8\theta(1-\theta)$ and $r=\lceil9/g\rceil$ in (2). Then $9\le gr\le9+g$. The numerator in $rJ$ contributes at least $\ln\Theta(\pi^2/9)>0.5264$. For the denominator use $\Theta(Y)\le1+2e^{-Y}/(1-e^{-3Y})$ with $Y=\pi^2 2^{2r/5}/(9+g)$. On $[1/65,1/20]$ one has $g\le0.38$ and $r\ge24$, giving $\ln\Theta(Y)<0.0004$. On $[1/20,1/4]$ one has $g\le1.5$, $r\ge6$, and $\ln\Theta(Y)<0.015$. Thus $J>B g/(9+g)$ with $B=0.526$ and $B=0.51$ on the two respective intervals. On each,

```math
 \frac{13J}{\theta}>
 \frac{104B(1-\theta)}{9+8\theta}>\ln(2e/\theta).
```

For the second comparison the minimum of the difference occurs at an endpoint. Its derivative has the sign of $(9+8\theta)^2/\theta-17\cdot104B$, decreasing on these intervals. The four endpoint inequalities are strict. For $1/4\le\theta\le2/3$, take $g=1.5$, $r=6$ instead, giving $13J>\ln3$. These strict margins absorb the polynomial in (2) and the number of types throughout both ranges. The expectation tends to zero. [Rational certificate for the numerical inequalities](verify_random_permutation_bounds.py)

## The dependence on a small measure

Now let $H\to0$. Uniformly, $\rho\gg H$ by the native dissociation bound. Also $aH^2/\ln a\to\infty$ by $d<a$ and the degree estimate for the measure. [Dissociation and degree estimates](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime) · [Dobrowolski's estimate](https://doi.org/10.4064/aa-34-4-391-401)

Set $k=\lceil(A+\epsilon)/H\rceil$, taking $A=\ln3$ for all words and $A=\ln2$ for the fraction with a competitor. The following estimates also apply to the latter count because its additional factor is at most one.

1. For $\theta\le H^2$, absorb the polynomial in (1) into an absolute constant to the power $s$. This gives $P_\tau\le(C\theta/H)^{s/2}\le(C\sqrt\theta)^{s/2}$. Once $k\ge10$, $TP_\tau^k\le(C'\theta^{3/2})^s$. Summation over at most $3(s+1)$ types for each $s$ gives $o(1)$.
2. For $H^2<\theta<\delta$ choose $r=\lceil1/\min(H,\theta)\rceil$ and $g=8\theta(1-\theta)$ in (2). Then $rH\ge1$ and $t$ is bounded above. The positive function $\ln[\Theta(t)/\Theta(e^2t)]$ tends to one at zero by Poisson summation. It has a positive lower bound here. Hence $J\ge c\min(H,\theta)$ with absolute $c>0$. The conditioning factor is absorbed in $P_\tau\le\exp[-ca\min(H,\theta)/2]$. For $\theta\le H$, use $\ln T/a\le\theta\ln(2e/\theta)\le\theta\ln(2e/H^2)=o(\theta/H)$. For $\theta\ge H$, choose $\delta>0$ fixed so small that $\delta\ln(2e/\delta)<c\ln2/4$. In both cases the remaining exponential decay absorbs the polynomial number of types.
3. For $\theta\ge\delta$, take $g=8\theta(1-\theta)$ and $r$ nearest to $1/(2H)$. Poisson summation gives $J=H+r^{-1}\ln[\Theta(gr)/\Theta(gr e^{-2rH})]\ge H(1-O_\delta(e^{-c_\delta/H}))$. After conditioning, $P_\tau\le e^{-aH(1-o(1))}$ uniformly. Sum the appropriate counting weights, whose totals are $e^{aA}$. The fixed $\epsilon$ gives an exponentially decreasing bound.

The coefficient $\ln2$ for recovery of almost all words cannot be decreased in a width-first small-measure limit if such sources exist. For a fixed source the number of readings possible in one row is at most $O_\alpha((1+a)^d)e^{aH}$ by counting native endpoints. Recovering a fraction bounded away from zero forces this number to the power $k$ to exceed a fixed multiple of $2^a$. Taking width to infinity first gives $kH\ge\ln2$. The same lower bound applies to exact recovery, where the sufficient coefficient above is $\ln3$.

## Why the random test is equivalent in the prime group

If $|\Sigma|\ge e^{ca}$ uniformly, the shattering bound for the first binary representative of each sum gives $D\ge c_1a$ for some $c_1>0$. Thus (1) handles types with $\theta$ below a fixed small cutoff, using a fixed $k$ and the summable-tail argument above. For the other types a direct prime-group estimate suffices. In the iid law with digit proportions $p_j$, choose the two most frequent symbols. If the smaller of their probabilities is $b$, every digit can be sampled as an independent fair choice between these symbols with probability $2b$, and from the residual law otherwise. Here $b\ge\theta/2$. Within a dissociated mask the fair choices give distinct sums after revealing all other information, since their increments have the same nonzero scalar. If $L$ choices remain, the peak is at most $2^{-L}$. Averaging over $L$ and conditioning on the type gives

```math
 P_\tau\le(a+1)^3(1-b)^D\le(a+1)^3(1-\theta/2)^D.
```

This gives exponential decay bounded away from zero above the cutoff. Taking $k$ sufficiently large absorbs $3^a$ and makes the expectation tend uniformly to zero. Conversely, an expectation smaller than two ensures some tuple distinguishes all words, since every surviving nonzero difference occurs with its negative. Then $|\Sigma|^k\ge2^a$. Both implications use only the original finite group. [Binary representatives and shattering bound](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) · [Equivalence with the uniform weighted selection](recovering-every-subset-by-permuting-one-prime-power-list.md)
