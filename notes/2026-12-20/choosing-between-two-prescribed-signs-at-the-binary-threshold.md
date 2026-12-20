# Choosing between two prescribed signs at the binary threshold

At every sampled position prescribe two independent random signs, one for that power and one for its immediate successor. We ask for zero sum using **exactly one of the two offers** at almost every position. The signs are fixed before the choice, even where both offers have the same sign.

The proof uses the [matching in one finite level](permuting-the-target-words-at-the-exact-binary-threshold.md#matching-in-one-finite-level) with the bitwise exclusive-or as the label. We also bound the number of possible answers for typical inputs and show that every answer uses approximately half of each type.

## The experiment

For an odd prime $p$ take $n=\lceil\log_2 p\rceil$, and $x$ of order at least $n$ in $\mathbb F_p^\times$. Let

~~~math
       k=\left\lceil\log_2 \#\left\{
          \sum_{i=0}^{n-1} u_i x^i : u_i\in\{0,1\}
                                     \right\}\right\rceil .
~~~

Fix $0<\delta<1$. Sample $K$ uniformly among $k$-sets in $[0,n)$ with successive gaps greater than $\lfloor(1-\delta)n/k\rfloor$, on the line or including the wraparound gap. Give each $i\in K$ the two offers

~~~math
                        \sigma_i x^i,\qquad \tau_i x^{i+1},
~~~

where the $2k$ signs are independent and fair. The second exponent is allowed to equal $n$. Write $I,J\subseteq K$ for the sets where we take the first and second offers, respectively. For $\eta>0$ a solution must satisfy

~~~math
  \boxed{\displaystyle
  \begin{aligned}
      &\sum_{i\in I}\sigma_i x^i+
             \sum_{i\in J}\tau_i x^{i+1}=0\pmod p,
            \qquad |I\mathbin{\triangle} J|\ge(1-\eta)k,
     \\ &\sum_{i\in I}\sigma_i=0,\qquad
             \sum_{i\in J}\tau_i=0.
  \end{aligned}}                                                     \tag{1}
~~~

The exceptional sites allow both offers or neither. The two sign balances are separate integer equalities.

**Theorem.** If uniform exponential growth fails, there is a sequence of inputs with $k\to\infty$ and $k=o(n)$ having the following properties. For any fixed $\delta,\epsilon\in(0,1)$ and all sufficiently small fixed $\eta>0$, outside a fraction at most $e^{-ck}$ of samples $K$, all but a fraction at most $e^{-ck}$ of the sign pairs satisfy

~~~math
  \begin{aligned}
       &1\le\#\{(I,J)\text{ satisfying (1)}\}\le e^{\epsilon k},
     \\ &\left||I|-k/2\right|,\ \left||J|-k/2\right|\le\epsilon k
                     \qquad\text{for every solution.}
  \end{aligned}                                                       \tag{2}
~~~

Here $c>0$ can depend on the fixed parameters. The upper bounds in (2) hold even when the two balances are dropped. With the balances, there is a stronger restriction. For each of the four ordered sign pairs $`(a,b)\in\{-1,1\}^2`$, each solution has $k/8\pm\epsilon k$ sites of that sign pair where only the first offer is taken, and the same estimate for sites where only the second is taken. The existence conclusion holds for every fixed $\eta>0$. In fact the signs can be mapped to the signs obtained by reversing those on $I,J$ by a permutation of all input pairs preserving the signed total and both balances everywhere, with the required number of single reversals on all but an exponentially small fraction.

Thus an obstruction on a fixed positive fraction of inputs to selecting between these two prescribed signs would suffice for growth, if it holds on a fixed positive fraction of the samples at every sufficiently sparse eligible prime and multiplier. The offers here are at adjacent positions, regardless of how far apart the sampled sites are.

## Hiding one bit behind each label

Use the same [long reductions and critical width](permuting-the-target-words-at-the-exact-binary-threshold.md#the-critical-width) at nontorsion units $\beta$ of degree $d$ with $H=\ln M(\beta)\to0$, $M=nH$, $d\ln(6n)=o(M)$ and $M/k\to\ln2$. We work at the unit and reduce at the end. Indeed every equality of the bounded digits here through exponent $n$ agrees at the unit and prime, since a nonzero difference with coefficient bound four has absolute norm at most $(4(n+1))^d e^{nH}\lt p$ eventually.

Let $A_i,B_i$ be independent uniform bits and set $\sigma_i=2A_i-1$, $\tau_i=2B_i-1$. Define the level $Z$ and the label $D$ by

~~~math
     Z=\left(\sum_{i\in K}(A_i+\beta B_i)\beta^i,
                        \ \sum_i A_i,\ \sum_i B_i\right),\qquad
                       D_i=A_i\oplus B_i ,
~~~

where $\oplus$ denotes addition modulo two. The [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives $T=|\mathop{\rm supp} Z|\le e^{M+o(k)}$ including the two counts.

Given $D$, the bits $A_i$ are still independent and fair. In the first coordinate of $Z$ the weight on $A_i$ is $(1+\beta)\beta^i$ when $D_i=0$ and $(1-\beta)\beta^i$ when $D_i=1$, up to a fixed additive offset in the latter case. For two independent copies conditional on this label, the difference at each site is zero with probability $1/2$, and otherwise has the weight of that site with a fair sign.

Apply the [coloured return estimate (4)](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-bound-with-random-colours-and-several-multipliers) with colours given by $D_i$. The two nonzero multipliers are $1+\beta$ and $1-\beta$. Each is available in just one colour with probability $1/2$ there, hence the two charges in that estimate are

~~~math
     d_+=d_-=\tfrac12\ln2,\qquad d_++d_-=\ln2=\lim M/k .
~~~

This calculation uses the colours **before** averaging the logarithms. The two extra counts can only decrease the collision probability. In the notation of that estimate take the position interval of length $n$ and allow the extra successor as part of the multiplier. The gap bound and its positive slack hold for every fixed $\delta$. Consequently for each fixed $\xi>0$, outside an exponentially small fraction of the samples, all but an exponentially small fraction of the labels satisfy

~~~math
         \sum_z P_D(z)^2\le e^{-M+\xi k},\qquad
              P_D(z)=\Pr\{Z=z\mid D,K\}.                            \tag{3}
~~~

Here we used Markov's inequality on the fraction of bad labels given $K$.

## Complementing the label

Fix such a sample. Keep only the labels satisfying (3), whose fraction $f$ among all labels satisfies $f\ge1-e^{-ck}$ for some $c>0$. On this restriction each retained label is equally likely. Write $p_z$ for the level probabilities and $\mu_z$ for the label distribution within level $z$. For $Q_z=2^k\sum_D\mu_z(D)^2$ we have

~~~math
 \begin{aligned}
   \mathbb E\sqrt{Q_Z}
    &=\frac1f\sum_z\sqrt{2^{-k}\sum_{D\ {\rm retained}}P_D(z)^2}
   \\ &\le\sqrt{T e^{-M+\xi k}/f}.
 \end{aligned}                                                       \tag{4}
~~~

Indeed $p_z\mu_z(D)=2^{-k}P_D(z)/f$ for a retained label, and Cauchy–Schwarz over the levels gives the inequality.

In each level apply [the finite matching bound (2)](permuting-the-target-words-at-the-exact-binary-threshold.md#matching-in-one-finite-level) to complementing $D$ and radius $\eta k$. By (4) the total failure probability among retained inputs is at most

~~~math
                \sqrt{T e^{-M+\xi k}/f}\ e^{-\eta^2 k/4}.
~~~

This is exponentially small if $\xi<\eta^2/4$. Extend the permutation by the identity on omitted inputs. Write $A',B'$ for the new bits and let $I$ be the sites where $A_i$ changed, $J$ those where $B_i$ changed. A label bit changed exactly when **one** of the two bits changed. Also $`A_i-A'_i=\sigma_i\mathbf1_{i\in I}`$ and $`B_i-B'_i=\tau_i\mathbf1_{i\in J}`$. Preservation of the three level coordinates gives all the equalities in (1). This proves the existence and permutation statements.

The same proof covers a fixed nonzero integer multiplier $c\ne\pm1$ instead of $\beta$ in the second offer, with $cx^i$ in place of $x^{i+1}$. More generally it covers any fixed integer polynomial in $\beta$ nonzero and different from $\pm1$ at the units in question. The embedding and norm bounds incur only a fixed increase in the width and coefficient bound.

## Counting the choices left by the signs

Use an auxiliary independent random choice at every site. For $0<t<1$ and $0<r<1/4$ use probabilities

~~~math
 \begin{array}{c|cccc}
       &\text{first only}&\text{second only}&\text{both}&\text{neither}\\ \hline
       & (1-r)t &(1-r)(1-t)& r/2 & r/2 .
 \end{array}
~~~

Also sample the two signs. The resulting digit has probability $r/2$ of zero, and otherwise is a fair sign times one of the four multipliers

~~~math
      1,\quad\beta,\quad 1+\beta,\quad 1-\beta
~~~

with respective unconditional type probabilities $(1-r)t,(1-r)(1-t),r/4,r/4$. This time use just one colour in the same return estimate, with no balance constraints. The total charge is at least the sum of the first two charges, which is at least

~~~math
             -2\ln((1+r)/2)>\ln 2 .
~~~

The first inequality follows by maximizing the product of $1-(1-r)t$ and $1-(1-r)(1-t)$. Thus for each fixed $r,t$ and $\xi>0$, outside an exponentially small fraction of samples $K$, the probability over both signs and choices of sum zero is at most $e^{-M+\xi k}$.

First take $t=1/2$. Each choice $(I,J)$ with at most $\eta k$ exceptions has probability at least

~~~math
      \exp\left(-k\left(\ln2-\ln(1-r)
                          +\eta\ln((1-r)/r)\right)\right).
~~~

Choose $r$ small, then $\eta$ and $\xi$ sufficiently small in terms of $\epsilon$ and $r$. For the indicated samples the mean number of solutions over random signs, even without the balances, is at most $e^{\epsilon k/2}$ by $M/k\to\ln2$. Markov gives the count bound in (2).

For the sizes we may decrease $\epsilon$ to be below $1/4$. If either bound fails, for $\eta<\epsilon/4$ the fraction $u$ of first offers among the single choices satisfies $|u-1/2|>\epsilon/2$. Indeed each of $|I|/k,|J|/k$ differs from $u,1-u$ respectively by at most $\eta$. For $u\ge1/2+\epsilon/2$ use $t=1/2+\epsilon/2$, and for $u\le1/2-\epsilon/2$ use $t=1/2-\epsilon/2$. Then

~~~math
        -u\ln t-(1-u)\ln(1-t)
                   \le -t\ln t-(1-t)\ln(1-t)\lt\ln 2 .
~~~

For each offending choice the negative log probability per site under the corresponding bias is therefore at most

~~~math
         -t\ln t-(1-t)\ln(1-t)-\ln(1-r)+\eta\ln(2/r).
~~~

Take $r$ small, then $\eta$ and $\xi$ small enough that this is below $\ln2-3\xi$. Apply the sum-zero probability bound at both biases. The expected number of offending solutions is exponentially small. This proves (2) by taking the union of the finitely many exceptional events.

## Each of the four sign pairs

Allow the bias $t$ for the single choice to depend on the product $s=\sigma_i\tau_i$, using two fixed parameters $t_+,t_-$. Given the product, each individual sign is still fair. Hence after averaging, the digit law is unchanged from the preceding argument with $t=(t_++t_-)/2$. The unconditional probabilities of a double choice and of no choice stay fixed. The return bound therefore applies again.

Fix an arbitrarily small tolerance $0<\zeta<1/4$. Except on an exponentially small fraction of the sign inputs, each sign pair occurs $k/4\pm\zeta k$ times by the binomial tail bound. Each product occurs at least $k/3$ times if $\zeta$ is sufficiently small, so each product has at least $k/4$ single choices for small $\eta$. For a given product suppose the first fraction among those choices differs from $1/2$ by at least $\zeta$. Use $1/2+\zeta$ or $1/2-\zeta$ for that product, toward the excess, and $1/2$ for the other. As above the negative log probability per site of the given mask, conditional on the signs, is at most

~~~math
   \ln 2-\tfrac14\big(\ln 2-\mathcal H(1/2+\zeta)\big)
                 -\ln(1-r)+\eta\ln(2/r)
~~~

where $\mathcal H(u)=-u\ln u-(1-u)\ln(1-u)$. This again gives an exponentially small probability of even one such solution, by taking $r$, then $\eta$ and $\xi$ small enough.

Let $f_{ab}$ denote the number of first-only choices in cell $(a,b)$ divided by $k$. Its four coefficients on $1,a,b,ab$, defined by summing $f_{ab}$ times those functions over the cells, are respectively $1/2,0,0,0$ up to $O(\zeta+\eta)$. Indeed the product fractions give the first and last coefficients. The first balance gives the coefficient on $a$ up to the double choices. The second balance gives the coefficient on $b$ by subtracting the second-only choices and the exceptional sites from all sites. Inverting these four sums gives $f_{ab}=1/8+O(\zeta+\eta)$ in each cell. Subtraction gives the second-only counts too. This proves the stronger restriction by taking $\zeta$, then $\eta$, sufficiently small in terms of $\epsilon$.

All applications of the coloured estimate work on the line. For the circular version condition on the wraparound gap. If $g=\lfloor(1-\delta)n/k\rfloor$ then by the [two spacing counts](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#the-two-generating-functions) the probability of this conditioning is

~~~math
      \frac{n}{n-gk}\frac{\binom{n-gk}{k}}{\binom{n-g(k-1)}{k}}.
~~~

This is bounded below in terms of $\delta$, since the log of the binomial ratio is at least $-kg/(n-gk-k+1)$ by expanding the product. Thus the exponential estimates persist.

The proof leaves open the required obstruction to selecting the offers. It also leaves open whether all exceptional sites can be eliminated at this exact size.
