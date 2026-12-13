# How many coordinate changes a three-word return can hide

Let $`F`$ be monic integral of degree $`d`$ with unit constant term and at least one nontorsion root. For any even $`B\ge2`$ the probability $`p_{Bd}(F)`$ that three uniform independent width-$`Bd`$ binary words agree modulo $`F`$ satisfies
```math
 p_{Bd}(F)\le C\,d^{-1/10}(\log(2d))^{3/8}
     \left(8^{-B}\sum_{k=0}^B\binom Bk^3\right)^d .
```
The constant is absolute. The binomial factor, denoted by $`b_B^d`$, is the exact maximum at fixed degree and width and occurs at $`T^d\pm1`$. The degree-dependent gain holds for the full range of even block counts, including $`B=2`$. It holds more generally if $`F`$ fails to divide *every* polynomial of the form $`T^j-1`$, meaning that no positive $`j`$ satisfies $`F\mid T^j-1`$. [Exact fixed-factor maximum](the-largest-three-word-return-at-a-fixed-factor-degree.md)

## A test using several torus coordinates

Set $`A`$ to be the integral power-basis matrix of multiplication by $`T^d`$, with columns $`v_i`$. The paired-block Hölder bound in the preceding note gives
```math
              p_{Bd}(F)/b_B^d\le {\cal A}(\nu,S_*\nu).
```
Here $`\mathcal A`$ is Hellinger affinity, $`S(x,y)=(A^tx,A^ty)`$, and $`\nu`$ is the product, over $`d`$ coordinate pairs, of the probability density $`|\cos(\pi x)\cos(\pi y)\cos(\pi(x+y))|^B/b_B`$ on the two-torus. A single input coordinate $`X`$ in the first torus has nonnegative even Fourier coefficients $`a_B(j)`$ that decrease with $`|j|`$. In particular for every even $`B`$ we can choose an integer $`t\asymp\sqrt B`$ such that $`a=a_B(t)`$ lies in a fixed compact subinterval of $`(0,1)`$. [Binomial convolution formula and the choice of frequency](the-largest-three-word-return-at-a-fixed-factor-degree.md#a-uniform-deficit-away-from-the-two-maximizers)

We will use one additional property. For each nonzero integer $`h`$ the variable $`th X`$ modulo one has density bounded by an absolute constant, independently of $`B,h`$. Indeed
```math
 a_B(j)=\frac{\sum_\ell \binom B\ell^2\binom B{\ell+j}}
                   {\sum_\ell\binom B\ell^3}
       \le C\exp(-c j^2/B).
```
The binomial coefficients satisfy $`\binom B\ell\le C2^B B^{-1/2}\exp[-c(\ell-B/2)^2/B]`$ by Stirling's central bound and the consecutive coefficient ratios. Completing the square in the numerator and using $`\sum\binom B\ell^3\ge c8^B/B`$ proves the inequality. Thus $`\sum_{k\in\mathbb Z} a_B(kth)\le C'`$ by $`t\asymp\sqrt B`$. Fourier inversion gives the density claim. Any linear combination of independent input coordinates with at least one nonzero integer coefficient has the same bound after multiplication by $`t`$, since convolution preserves a density upper bound.

Each $`v_i`$ has at least two nonzero entries. Indeed it is a primitive integer vector by unimodularity. A singleton would say $`T^{d+i}=\pm T^k\bmod F`$ with $`0\le i,k<d`$. Since $`T`$ is a unit modulo $`F`$, this implies $`F\mid T^j-1`$ for some $`j>0`$.

For any set of output coordinates, use as a test the arithmetic mean of their characters at frequency $`t`$. Under $`\nu`$ these are independent complex variables of modulus one and mean $`a`$. Under $`S_*\nu`$ they are the characters $`\exp(2\pi i t\,v_j\cdot X)`$ of the vector of independent input coordinates. If an event $`E`$ has probabilities at least $`1-u`$ and at most $`v`$ under the respective laws, Cauchy–Schwarz on $`E`$ and its complement gives $`\mathcal A\le\sqrt u+\sqrt v`$.

## Separated columns and clustered columns

Let $`L=\lceil d^{1/5}\rceil`$ and $`r=\lceil C_0\log(2d)\rceil`$, with an absolute $`C_0`$ large enough that $`a^r\le d^{-2}`$. Use the Hamming distance of integer vectors, counting the coordinates in which two entries differ. If there are $`L`$ columns at mutual distance at least $`r`$, the squared absolute value of their mean character under $`S_*\nu`$ has expectation at most $`L^{-1}+a^r`$. Off-diagonal terms are products of at least $`r`$ Fourier coefficients, each at most $`a`$. The real part of the mean exceeds $`a/2`$ except with probability $`e^{-cL}`$ under $`\nu`$. Markov under the image law now gives $`\mathcal A\le C L^{-1/2}`$.

Otherwise take a maximal $`r`$-separated set of columns. The balls of radius $`r`$ about its fewer than $`L`$ members cover all columns. Choose a ball of size at least $`d/L`$ and center $`v_0`$ from the set. Discard the center. Write the remaining columns in the ball as $`v_i=v_0+w_i`$, where $`\#\operatorname{supp}(w_i)\le r`$, with $`N\ge d/L-1`$ choices. The $`w_i`$ are linearly independent, since $`v_0`$ and the original $`v_i`$ are distinct members of a basis.

Let $`J`$ be the set of input coordinates that occur in more than $`4r`$ of these $`w_i`$. There are at most $`N/4`$ of them by counting incidences. Drop the $`w_i`$ supported entirely on $`J`$, at most $`N/4`$ by independence. Denote the remaining set by $`I`$, of size $`n\ge 3N/4`$. Condition on the coordinates $`X_J`$. For
```math
 Z=n^{-1}\sum_{i\in I}\exp(2\pi i t\,w_i\cdot X),\qquad
 \gamma=E(Z\mid X_J),
```
each summand has conditional expectation of modulus at most $`a`$, because some coordinate outside $`J`$ occurs. Thus $`|\gamma|\le a`$. Varying an outside coordinate appearing $`e_\ell`$ times changes $`Z`$ by at most $`2e_\ell/n`$. We have $`\max e_\ell\le4r`$ and $`\sum e_\ell\le nr`$. Bounded differences applied to the real and imaginary parts gives
```math
        \Pr(|Z-\gamma|>\eta\mid X_J)
           \le 4\exp[-c n\eta^2/r^2].
```
Use $`\eta=C_1 r\sqrt{\log(2d)/n}`$ with $`C_1`$ large. The right side is at most $`d^{-4}`$, and $`\eta\to0`$ as $`d\to\infty`$.

Under $`\nu`$ the real mean of the $`n`$ selected output characters is at least $`a-\eta`$ except with probability at most $`d^{-4}`$ by Hoeffding. We bound the probability of that event under $`S_*\nu`$.

If $`v_0`$ has any nonzero coordinate outside $`J`$, then, given $`X_J`$, the phase $`t v_0\cdot X`$ modulo one has bounded density. The mean of the image characters is $`\exp(2\pi i t\,v_0\cdot X)Z`$. On $`|Z-\gamma|\le\eta`$, having real part at least $`a-\eta`$ forces $`\exp(2\pi i t\,v_0\cdot X)\gamma`$ to have real part at least $`a-2\eta`$. Since $`\gamma`$ is fixed by the conditioning and $`|\gamma|\le a`$, the admissible phase belongs to an arc of length $`O(\sqrt\eta)`$, possibly empty. Its probability is $`O(\sqrt\eta)`$ even though $`Z`$ and this phase can be dependent.

If $`v_0`$ is supported on $`J`$, the common phase can be included in each conditional expectation. The real conditional mean of the image characters then has the form
```math
        n^{-1}\sum_{i\in I} b_i\cos(2\pi\theta_i),\qquad
        0\le b_i\le a,\quad \theta_i=t (v_i)_J\cdot X_J .
```
If $`(v_i)_J=0`$, its outside support has at least two entries and $`b_i\le a^2`$. All these terms incur a deficit of at least $`a-a^2`$. If at least half the terms are of this kind, the desired event is impossible on $`|Z-\gamma|\le\eta`$ for sufficiently large $`d`$. Otherwise at least half have $`(v_i)_J\ne0`$ and their individual phases have bounded densities. For every index,
```math
        a-b_i\cos(2\pi\theta_i)\ge (a/2)(1-\cos(2\pi\theta_i)).
```
A mean deficit at most $`2\eta`$ requires at least $`n/4`$ indices with $`(v_i)_J\ne0`$ and $`1-\cos(2\pi\theta_i)\le 16\eta/a`$. Each such small-arc event has probability $`O(\sqrt\eta)`$. Markov applied to their count bounds the probability by $`O(\sqrt\eta)`$ without any independence assumption on the core phases.

In both cases the affinity is $`O(\eta^{1/4}+d^{-2})`$. Since $`n\gg d^{4/5}`$ and $`r=O(\log(2d))`$, this proves the claimed bound. The argument works for any integral unimodular block matrix with at least $`D`$ columns supported on two or more coordinates, with $`d`$ replaced by $`D`$ in the relative gain.

## A reciprocal companion with a repeated cyclotomic root

There is also a companion-matrix example. For $`d\ge3`$ put $`L=d-1`$ and $`F=(T^L-1)(T-1)`$. This polynomial is monic reciprocal with unit constant term. Its double root at one prevents $`F`$ from dividing any $`T^j-1`$ in characteristic zero, so all the columns in the theorem have support at least two.

At width $`2d=2L+2`$ each word has three sites in two residue classes modulo $`L`$ and two sites in the other $`L-2`$. The coordinate totals of three words agree in all classes with probability $`b_3^2 b_2^{L-2}`$. This is precisely triple agreement modulo $`T^L-1`$. The additional condition for agreement modulo $`F`$ is agreement of the first derivatives at one, since $`T^L-1`$ has a simple root there.

Condition on the vector of common totals $`S_j`$, $`0\le j<L`$. The three words are conditionally independent and uniformly distribute each total among its sites. For one word $`U`$,
```math
   U'(1)=\sum_{j=0}^{L-1}jS_j+
          L\sum_{j=0}^{L-1}\ \sum_{k:\ j+kL<2d} k U_{j+kL}.
```
The final double sum is an integer equal to a sum of $`L`$ independent variables in $`[0,3]`$ under this conditioning. Its conditional variance is $`O(d)`$. An interval of $`O(\sqrt d)`$ integers carries probability at least one half, so three independent copies agree with probability at least $`c/d`$. Therefore
```math
            p_{2d}((T^{d-1}-1)(T-1))\ge c\,b_2^d/d .
```
Even reciprocity and the absence of any finite-order block transition allow this polynomial loss. The example has only roots of unity. A stronger result for an irreducible polynomial with a nontorsion root must use that distinction.

## What arbitrary unimodular blocks permit

A uniform exponential-in-$`d`$ improvement requires more information than the number of changed columns. To see this, use two binary blocks of length $`d\ge2`$ with block transition $`A=I+uv^t`$, where $`u=2(e_1+e_2)`$, $`v_1=1`$, $`v_2=-1`$, and all remaining $`v_i=1`$. Since $`v^tu=0`$, this is unimodular. Every column has at least two nonzero entries. For three independent block pairs $`(X,Y)`$ the sum read by a word is $`X+AY=X+Y+u(v^tY)`$.

Their coordinatewise vectors $`X+Y`$ agree with probability $`b_2^d`$. Conditional on their common vector, the three $`Y`$ words are independent. At the $`k`$ coordinates where the common total is one, their bits are independent fair bits. The others are fixed. Thus $`v^tY`$ has a translated binomial $`(k,1/2)`$ law, independently for the three words. The conditional probability of equality of these three scalars is $`b_k\gg 1/(k+1)`$, by binomial concentration and Hölder on a central interval of length $`O(\sqrt{k+1})`$. Equality of the scalars suffices for equality of the actual readings. Hence this family has triple returns at least $`c\,b_2^d/(d+1)`$. It is an example for arbitrary integral block matrices. The arithmetic of multiplication by $`T^d`$ can impose additional restrictions.

The degree-power gain in the theorem controls each fixed factor. It still allows a subexponential return rate per site as $`B`$ grows, and summing over the full bounded-height catalogue can exceed the gain. The positive uniform decay exponent for nontorsion returns remains open.
