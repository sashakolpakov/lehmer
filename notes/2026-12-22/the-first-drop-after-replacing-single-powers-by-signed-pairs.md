# The first drop after replacing single powers by signed pairs

Start at half overlap for ordinary binary sums. Replace a fraction $t$ of the samples by two powers **sharing one fair bit**, keeping the expected number of bits unchanged. There is a positive entropy gain per replacement for an initial interval of $t$. We bound this interval below using the degree of an algebraic unit. A lower bound independent of the degree would imply uniform exponential growth.

## One experiment in the prime cycle

Take a nonzero multiplier $x$ and put $`y_i=x^i`$ for $`0\le i<n`$ at an $n$-bit prime. Use bits for entropy. For $M>0$ and $0\le t\le1/2$ form two independent lists.

* Take a Poisson number of ordinary weights $`y_i`$ of mean $(1-t)M$.
* Take a Poisson number of weights $`y_i+\sigma y_j`$ of mean $tM$.

Use independent uniform indices and independent fair signs $\sigma=\pm1$, allowing repetitions. Reveal the lists and use one independent fair bit on each weight. Let $G(t,M)$ be the mean entropy of the sum $Z$ given the lists. For its law $\mu$ at fixed lists put

~~~math
    R_i=\frac{\mu(Z+y_i)}{\mu(Z)},\qquad
    A_t=\frac1n\sum_i\min(1,R_i).
~~~

Choose $M$ by the first crossing $`\mathbb E A_0=1/2`$. At zero the overlap vanishes and it increases weakly and continuously to one. Indeed addition of independent noise increases overlap. For the limit, even the copies of $1$ alone give convergence to uniform on this fixed cycle by taking powers of the nontrivial Fourier coefficients of a fair bit, all of modulus below one.

Consider the gain per replacement and the first drop below a fixed margin $\gamma>0$,

~~~math
   B(t)=\frac{G(t,M)-G(0,M)}{tM},\qquad
   \tau=\inf\big(\{0\lt t\le1/2:B(t)\le\gamma\}\cup\{1/2\}\big).
~~~

**Result.** There are absolute constants $\gamma,c>0$ and $C$ sufficiently large with the following properties.

1. If $x$ reduces a nontorsion unit of degree $d$ and log Mahler measure $H\le1/1000$ satisfying $`d\ln(20n)+nH<(n-1)\ln2`$, put $D=d\ln(2d)$. Whenever $M/n\le1/4$ and $M\ge CD^2$,

~~~math
              B(t)\ge 2\gamma\quad(0\lt t\le c/D),
               \qquad \tau\ge c/D .                                 \tag{1}
~~~

2. If uniform exponential growth fails, there are such inputs of order greater than $p^{1/3}$ with $M/n\to0$, $M/D^2\to\infty$ and

~~~math
                  B(t)\longrightarrow0
                 \quad\text{at every fixed }0\lt t\le1/2 .              \tag{2}
~~~

Consequently $\tau\to0$ on those inputs. One can restrict the target to the small rates and long words in (1). In precise terms, a uniform positive lower bound on $M/n+\tau$ for those inputs at all sufficiently large primes and order above $p^{1/3}$ is equivalent to uniform exponential growth for the original ordinary list at order at least $n$.

The use of Poisson weights smooths the sample count. The [uniform split inequality](a-rational-inequality-for-one-uniform-split-of-binary-weights.md) removes the infinite series and the real crossing from the target.

## A derivative with a nonnegative correction

For now use any list in a finite abelian group, and any $M>0$. Conditional on the noise lists draw independent uniform positions, set $`a=y_i,b=y_j`$ and add independent fair bits $`B_1,B_2`$ in directions $a,b$. Write $`P=B_1\mathbin{\mathrm{xor}}B_2`$ and $`W=Z+aB_1+bB_2`$. Let

~~~math
 \begin{aligned}
    D_t&=\mathbb E\,\mathsf I(B_1;B_2\mid W),
    \\ K_t&=\tfrac12\mathbb E\big[
           \mathsf I(B_1;P\mid W)+\mathsf I(B_2;P\mid W)\big] .
 \end{aligned}
~~~

Here the informations are taken at fixed lists and test indices. We claim

~~~math
  \boxed{\displaystyle
     \frac{\partial_tG(t,M)}M=K_t-D_t,\qquad
             D_t\ll M^{-1/2}.}                                      \tag{3}
~~~

Write $I(a)$ for the information in adding a bit in direction $a$ and $I(a,b)$ for the joint information in adding the two bits to the given noise. By conditioning on parity,

~~~math
      \tfrac12(I(a+b)+I(a-b))=I(a,b)-\mathsf I(P;W).
~~~

Indeed conditioning on parity zero gives direction $a+b$ and parity one gives direction $a-b$ up to translation. Revealing the first bit makes parity equivalent to the second. Thus $`\mathsf I(B_1;P\mid W)=I(b)-\mathsf I(P;W)`$, with the analogous identity for the other bit. Subtract $(I(a)+I(b))/2$ in the preceding display and use $`\mathsf I(B_1;B_2\mid W)=I(a)+I(b)-I(a,b)`$. This proves the derivative identity by Poisson differentiation, since the derivative in a mean equals the expected gain from one more sample. Entropy is bounded by the number of bits, so termwise differentiation is valid.

The quantity $`D_t`$ is the expected loss in information about a fresh ordinary bit after adding one more ordinary bit. With the pair list held fixed in law, adding that bit just increments the ordinary count by one. Given the resulting count the positions still have the independent uniform law. Since the tested information is in $[0,1]$, the loss is bounded by the variation distance from a Poisson count of mean $(1-t)M$ to its translate by one. This equals its maximal atom by unimodality, proving (3).

## What the derivative measures on one word

We have the absolute estimate

~~~math
       \boxed{\displaystyle
          \big(\mathbb E[A_t(1-A_t)]\big)^2\ll K_t+D_t.}             \tag{4}
~~~

To prove it, let $v$ be the posterior probability vector on the four pairs of bits, given $W$. Let $`x_1,x_2,x_3`$ be the posterior means of the three signs associated with $`B_1,B_2,P`$, respectively. Each sign is the product of the other two. Write

~~~math
       Q(v)=\sum_{\rm cyclic}(x_1-x_2x_3)^2 .
~~~

Each summand is a squared covariance and is bounded by a constant times the corresponding posterior mutual information by Pinsker. Thus $`\mathbb E Q(v)\ll K_t+D_t`$.

The zeros of $Q$ on the probability simplex are exactly uniformity and the four point masses. Indeed if one mean vanishes so do the others, which forces uniformity by the four-point Fourier inversion. Otherwise the three equations force all moduli to equal one. At each zero, $Q$ bounds the squared distance to that zero locally. In mean coordinates the Jacobian of the three differences is the identity at zero. At a point mass conjugating by the diagonal matrix of the three signs gives the matrix with diagonal one and off-diagonal entries minus one, whose eigenvalues are $-1,2,2$. The mean coordinates are an invertible affine parametrization of the probability hyperplane.

Let $`v_{00},v_{10},v_{01},v_{11}`$ denote the four probabilities. Then

~~~math
     v_{00}\min_{e\in\{0,1\}}
         \sum_{u\in\{10,01\}}\min(1,|v_u/v_{00}-e|)
                      \ll \sqrt{Q(v)},                              \tag{5}
~~~

with value zero on the left at $`v_{00}=0`$. Near uniformity take $e=1$, near the point mass at $00$ take $e=0$, and near other point masses use $`2v_{00}`$. Elsewhere use compactness.

Condition on the actual input bits being $00$, which weights the law of $v$ by $`4v_{00}`$. The two ratios in (5) then use translates $-a,-b$ at $Z$. Reflection about half the total of the fixed weights, meaning $z\mapsto\sum w-z$, preserves the uniform word law by complementing every bit. Thus these ratios jointly have the law of $`R_i,R_j`$. Replacing them by $`L_i=\min(1,R_i)`$ and $`L_j`$ can only decrease the left-hand costs. For numbers in $[0,1]$,

~~~math
       L_i(1-L_j)\le \min\{L_i+L_j,2-L_i-L_j\}.
~~~

Average over the two independent indices at fixed lists and word, and then over the lists and word. Equation (5) and Cauchy–Schwarz give (4).

Combining (3)–(4), for an absolute $`c_1>0`$,

~~~math
       B(t)\ge\frac{c_1}{t}
            \int_0^t\big(\mathbb E[A_s(1-A_s)]\big)^2\,ds
                                  -O(M^{-1/2}).                     \tag{6}
~~~

This estimate needs no unit or prime assumption. In particular a loss of the initial gain requires most of the averages $`A_s`$ in the interval to move near zero or one, in the joint experiment over $s$, lists and words.

## Keeping the initial gain

Under the hypotheses of (1) take $C$ sufficiently large and $c$ sufficiently small. We show for every $0\le s\le c/D$,

~~~math
                    \mathbb E(A_s-1/2)^2\le 1/8.                    \tag{7}
~~~

First the [ordinary variance bound (2)](localization-of-the-posterior-for-ordinary-powers.md#experiment-and-conclusion) for Poisson sampling at $q=M/n$ makes $`\mathbb E(A_0-1/2)^2`$ arbitrarily small by increasing $C$. Indeed $d\ln(2d+2M)/\sqrt M$ is then uniformly small, as seen by writing $\sqrt M=uD$, $u\ge\sqrt C$.

Couple both experiments to the same ordinary list of mean $M'=(1-s)M$. To get the original one add an independent ordinary list of mean $sM$. To get the other add an independent signed-pair list of the same mean. Each addition has at most $sM$ bits of expected entropy. The [short-interval estimate (7b)](localization-of-the-posterior-for-ordinary-powers.md#a-larger-range-for-the-added-edges-on-powers) at ordinary rate $M'/n$ bounds the loss of mean information about a fresh ordinary bit in either addition by a constant times

~~~math
        \frac{d\ln(2d+2K)}{\sqrt K}+\eta\sqrt K+
                                      \frac{sM}{\eta M'} .
~~~

With $\sqrt K=L D$ and $\eta=1/(L^2D)$ this is $O((1+\ln L)/L+cL^2)$ for any large fixed $L$ provided $C\ge 2L^2$. By the [posterior comparison (6)](localization-of-the-posterior-for-ordinary-powers.md#local-posteriors-and-variance), the mean square change of the average overlap score in either addition is at most an absolute constant times the same bound. Indeed the score is a $4$-Lipschitz function of the binary posterior on the event that the tested bit is zero. Choose $L$ large, $C$ sufficiently large and $c$ small. The triangle inequality in mean square proves (7).

Now $`\mathbb E[A_s(1-A_s)]\ge1/8`$. Equations (3)–(4) give a uniform positive lower bound on the derivative divided by $M$ throughout this interval, after one more increase in $C$. This proves (1) for some absolute $\gamma>0$.

## Why a fixed interval would suffice

Under failure take the [arbitrarily long inputs at the ordinary crossing](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth). Thus $H\to0$, $M\sim nH/\ln2$, $d\ln(20n)=o(\sqrt{nH})$, and

~~~math
                          G(0,M)=M-o(M).
~~~

The entropy assertion follows from the ordinary entropy limit there by monotonicity on either side of the crossing. For any mixture $t$, conditional on at most $2n$ samples, the sum is a reading with total absolute coefficient sum at most $4n$. The [embedding count](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit) bounds the log support in bits by $nH/\ln2+O(d\ln(20n))$, also after reduction. Above $2n$ charge the number of bits, contributing $o(1)$ in expectation by the Poisson tail. Hence uniformly in $t$,

~~~math
                    G(t,M)-G(0,M)\le o(M).
~~~

The lower bound in (6) proves (2). In fact for each fixed $t>0$ the integral in (6) tends to zero. This proves the claimed necessity of arbitrarily early drops under failure.

Conversely, if the ordinary binary count grows uniformly exponentially, the maximum size $m$ of a sublist with distinct subset sums is $\gg n$ by the [shattering bound](a-common-erasure-experiment-at-the-critical-sample-size.md#what-uniform-exponential-growth-would-imply). The [rotation argument (9)](one-decision-for-almost-all-powers-on-a-single-word.md#the-remaining-finite-inequality) gives $`1/2=\mathbb E A_0\le2M/m`$, so $M/n$ alone is bounded below. This proves the equivalence.

The loss $d\ln(2d)$ in the length of the proved interval is unbounded. Neither the positive derivative at zero nor a bound on its own at each fixed degree proves that the first drop stays away from zero.
