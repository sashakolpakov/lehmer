# What remains independent after conditioning on a signed return

Choose two independent binary subsets at the same bias, then condition on their sums being equal. We can observe both subsets at every position outside one residue class. On a slow input, even joint tests on the observed sites must resemble their unconditioned values in the precise sense below. One consequence is an exponential bound on **all orders of dependence** on positions missing just one residue class, for stationary limits at a fixed unit. It allows the sites to be arbitrarily far apart.

## The finite estimate

Write $\pi$ for the law of two independent bits, each equal to one with probability $t\in(0,1/2]$. The difference digit has probabilities $1-q,q/2,q/2$ at $0,1,-1$ with $q=2t(1-t)$. Read the first $n$ powers, starting at one, of a nontorsion algebraic unit $\alpha$ of log measure $H>0$. Equivalently one may use any reduction into a prime field preserving all the signed returns on those sites. Let $M$ be the logarithm of the number of distinct ordinary binary sums and let $\nu$ be the law of the pairs of bits conditioned on a zero reading of the differences.

Take $2\le r\le n$ with $\mathbb Q(\alpha^r)=\mathbb Q(\alpha)$. Define

~~~math
                  B_r=(M-nH)_++rH+C nH e^{-c q/(rH)}
~~~

with absolute positive constants. At each residue class $a$ modulo $r$ let $U_a$ be its complement in $[0,n)$. Then, for **every** assignment $w$ of pairs of bits on $U_a$,

~~~math
                   \nu_{U_a}(w)\le e^{B_r}\pi^{U_a}(w).              \tag{1}
~~~

Any other law $\mu$ supported on the return obeys

~~~math
             D(\mu_{U_a}\Vert\pi^{U_a})
                        \le B_r+D(\mu\Vert\nu).                       \tag{2}
~~~

Here $D$ denotes relative entropy in nats. In particular one may further condition on a subfamily at the price of minus the log of its conditional probability. The estimates also hold on retaining only the difference digits.

For a finite nonempty set $J\subseteq[0,n)$ missing $l\ge1$ residue classes modulo $r$, let $\mu_{s+J}$ denote the law on its translate by $s$, with the coordinates identified with $J$. Then

~~~math
     \boxed{\displaystyle
        \sum_{s:\ s+J\subseteq[0,n)}
          D(\mu_{s+J}\Vert\pi^J)
                \le\frac{r|J|}{l}\big(B_r+D(\mu\Vert\nu)\big).}        \tag{3}
~~~

For example, if $r\ge2|J|$ the factor $r/l$ is at most two. If $J$ consists of even positions one may use $r=2$ for sets of arbitrary size, subject to the field condition. In (3) the sum is over integer translations, with no spacing requirement.


## Leaving a progression free

Let $C_n$ be the return probability. It is at least $e^{-M}$ by Cauchy–Schwarz on the distribution of either binary reading. Given the pairs on $U_a$, the remaining sites must hit one prescribed difference. The probability of that difference is at most the probability of zero on the remaining sites. Indeed the Fourier transform is a product of nonnegative terms $1-q+q\cos y$, so every coefficient has modulus at most the constant term. This argument takes place before reduction, since the complete return event is preserved.

After division by the first power the remaining list is consecutive powers of $\alpha^r$, whose log measure is $rH$ by the field hypothesis. Its length $m$ satisfies $m\ge n/r-1$. The [Gaussian comparison for a finite progression](individual-even-coefficients-of-the-signed-return-polynomial.md#a-finite-upper-bound-from-the-collision-probability) gives the upper bound

~~~math
         \exp\big(-mrH+C mrH e^{-c q/(rH)}\big)
             \le\exp\big(-nH+rH+C' nH e^{-c q/(rH)}\big)
~~~

on the return there. When $q/(rH)$ is bounded this follows trivially by enlarging the constant. Division by $C_n$ proves (1). For (2) split the log density ratio using $\nu_{U_a}$ as the intermediate law. Data processing bounds the first term by $D(\mu\Vert\nu)$ and (1) bounds the second.

For any subset of $U_a$, its relative entropy against the product law is bounded by the sum over its sites of the full chain rule terms on $U_a$ in increasing order. This is because conditioning on more of the past can only increase the expected relative entropy of the next letter against $\pi$. Sum over all translates of $J$ inside $U_a$. Each position occurs at most $|J|$ times. Then sum over $a$. Each translate fitting in $[0,n)$ is counted exactly $l$ times. This proves (3). The proofs for difference digits use their product law and the same conditioning.


## The original prime field

For the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) write $h=M/n$, $Q=2M-\ln Y_{2n}$ at the selected multiplier, and $n=2^j$. Here $Y_{2n}$ is its binary support size at twice the width. The [field statement (5)](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions) and the [scale estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) give a lift preserving the complete return event with

~~~math
    H\sim h,\qquad M-nH=O(Q),\qquad Q\ll M/j,
         \qquad \mathbb Q(\alpha^r)=\mathbb Q(\alpha)
                             \quad (1\le r\le1/h)
~~~

eventually. Preservation follows also from the norm bound $n^{\deg\alpha}e^{nH}<p$ there. Thus

~~~math
               B_r\ll Q+rh+M e^{-c' q/(rh)}.                         \tag{4}
~~~

At fixed bias for any fixed $r$, take sets $J$ missing one residue class and of diameter at most $n/2$. For the conditioned law $\nu$ the mean total variation from $\pi^J$ over fitting translates tends to zero provided

~~~math
                    |J| h\left(1/j+e^{-c' q/(rh)}\right)=o(1).
~~~

Indeed apply (3), (4) and Pinsker's inequality, using $j\le n$. The sizes here can grow faster than $1/h$. The conclusion applies to observing both subsets, so includes tests of their intersection pattern, and the locations may depend on the multiplier.


## Prediction after hiding any one class of the past

There is a stronger sense in which the dependence on the past must involve many positions. Order the $n$ sites from first to last, write $W_i$ for the observed pair of bits, and set

~~~math
      L_i(F)=\mathbb E_\nu
        D\big(\mathcal L_\nu(W_i\mid W_F)\Vert\pi\big)
                          \qquad (F\subseteq[0,i)).
~~~

This is the expected reduction of log loss relative to predicting with the original bit law. Write $L_i$ for the value using the entire past. For $r\ge2$ and $a\not\equiv i\bmod r$, use $L_i(r,a)$ for prediction from all past positions **except** those congruent to $a$.

For the selected inputs, suppose $q/h\to\infty$ and $2\le R\le 1/h$ satisfies

~~~math
            R^2/j\to0,\qquad
                       Rh\ln(2R)=o(q).
~~~

Then

~~~math
 \boxed{\begin{aligned}
       \sum_{i\lt n} L_i&=(1+o(1))M,
       \\ \sum_{i\lt n}\max_{\substack{2\le r\le R
                             \\ 0\le a\lt r,\ a\not\equiv i\bmod r}}
                         L_i(r,a)&=o(M).
 \end{aligned}}                                                       \tag{5}
~~~

The first sum is the total relative entropy $-\ln C_n$ by the chain rule and conditioning. It is at most $M$. The Gaussian estimate above on the whole word gives at least $nH(1-Ce^{-c q/H})=(1-o(1))M$. For the second sum, replace each maximum by a sum. For each $r,a$, the sum over $i\in U_a$ is exactly $D(\nu_{U_a}\Vert\pi^{U_a})$ by the chain rule. Thus the second sum is at most $\sum_{r=2}^R r B_r=o(M)$ by (4), using also $R^3/n\to0$. This allows the modulus and omitted class to vary with the position, chosen before seeing the word.

At a fixed bias the first line continues to hold if the entire past is replaced by only the most recent $o(n)$ sites, for a suitable common length. Indeed let $\alpha$ be the lift of degree $d$. At a cut $i$ the normalized sum of the preceding digits in a returning word is

~~~math
           S_i=\sum_{a\lt i}\alpha^{a-i}\xi_a
                =-\sum_{i\le a\lt n}\alpha^{a-i}\xi_a .
~~~

At every conjugate one of the two sums has modulus at most $n$. By partitioning the real embedding coordinates, including both coordinates for each complex pair, into intervals of length $1/2$, one gets at most $(6n)^d$ states. Distinct algebraic integers in one box would have nonzero difference of absolute norm less than one. The future given the past depends only on $S_i$ since the unconditioned letters are independent. Thus the mutual information across every cut is at most $d\ln(6n)=o(M)$ by the cited scales.

Partition the word into $k$ consecutive blocks of lengths differing by at most one, with $k\to\infty$ so slowly that $kd\ln(6n)=o(M)$. Forgetting the past before the start of each block loses at most $d\ln(6n)$ per block by the chain rule for mutual information. Remembering the last $\lceil n/k\rceil$ sites gives at least as much information as the past in the current block. This proves the assertion.


## Stationary limits at a fixed unit

Fix $\alpha,t$ and take any stationary limit $\omega$ of the conditioned words as viewed from a uniformly random site while $n\to\infty$. For example extend each word by zeros outside its interval and take any subsequential limit on fixed finite windows. Shift invariance follows since a unit shift affects the average by at most two boundary terms. The elementary embedding box count gives $M\le nH+(\deg\alpha)\ln(6n)$.

For every finite $J\subset\mathbb Z$ missing $l\ge1$ residue classes modulo $r$ under the field hypothesis, we obtain

~~~math
       \boxed{\displaystyle
          D(\omega_J\Vert\pi^J)\le
              C\frac{r|J|}{l}H e^{-c q/(rH)}.}                       \tag{6}
~~~

This follows from (3) by convexity, continuity on the finite alphabet and the vanishing fraction of sites where the window is truncated. The bound applies to every finite $J$ after passage to the limit. For a fixed omitted class $a\not\equiv0\bmod r$, the average log loss reduction for predicting the pair at zero given **the entire past outside that class** is at most $C rH e^{-c q/(rH)}$. Indeed first use just a fixed finite past. Translate the test over the word. Group the translates by the omitted class in absolute coordinates and bound by the full chain rule on each complement as in (5). Divide by $n$, pass to the limit by convexity of expected conditional relative entropy against a fixed law, and then increase the past to infinity by convergence of conditional probabilities.

The statements for the stationary limit are upper bounds. The lower bound on full prediction in (5) uses past lengths that can grow with the input. In particular these estimates leave open whether there exists an infinite sequence of eligible inputs with $h\to0$ exhibiting (5). Each word uses powers of one multiplier, which can vary between inputs.
