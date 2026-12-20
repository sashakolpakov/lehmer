# The degree of the common real recurrence from the Poisson return probability

## One bound for all energy cutoffs

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Put $g_i=x^i$ for $0\le i<n$ and write

~~~math
 \begin{aligned}
      S&=\ln\left|\left\{\sum_{i\in I} g_i:I\subseteq[0,n)\right\}\right|,
            &s&=S/n,
      \\ E(a)&=\sum_{i\lt n}([a x^i]_p/p)^2,
            &F(t)&=-\ln\mathbb E_{a\bmod p}
               \exp\left(-t\sum_{i\lt n}(1-\cos(2\pi ag_i/p))\right).
 \end{aligned}
~~~

Use centered residues. For $B\ge0$ let $d_B$ be the degree of the least common monic rational recurrence for the rows $`([a x^i]_p/p)_{i<n}`$ with $E(a)\le B$, in the range of the [common recurrence theorem (1)](one-real-recurrence-at-energy-inverse-to-the-binary-growth-rate.md#the-bound-at-the-original-width). Equivalently take their bi-infinite extensions by that theorem and use their least common annihilator. The polynomial has integral coefficients and constant term of modulus one. Its degree is zero if all the rows vanish.

There is an absolute $\gamma>0$ such that for all sufficiently small $s$, with $`B_*=\gamma/s`$,

~~~math
       \boxed{\displaystyle
         S-F(s)\ \ge\ \frac{\ln2}{2}\,d_{B_*}
                      +\frac12\int_1^{B_*} d_B\,\frac{dB}{B}.}          \tag{1}
~~~

The left side is exactly $\ln\mathbb E_a\exp(s\sum_{i<n}\cos(2\pi ag_i/p))$. In fact let $C_{\rm bin}$ be minus the log probability that two independent fair binary sums agree. The proof gives the same lower bound even for the smaller quantity $C_{\rm bin}-F(4s)$, since $C_{\rm bin}\le S$ and $F$ is nondecreasing. For every $`0\le B\le B_*`$,

~~~math
              S-F(s)\ge\frac{d_B}{2}
                                \ln\frac{2B_*}{\max(1,B)} .             \tag{2}
~~~

For $B=o(1/s)$ this gives at least $(1/2-o(1))d_B\ln(1/(s(1+B)))$ as $s\to0$. On the [sequence forced by failure of uniform growth](a-fixed-energy-test-from-the-rank-of-random-columns.md#from-random-columns-to-a-fixed-fraction), $S-F(s)=o(S)$. Thus $`d_{B_*}=o(S)`$ there, and the **integral** in (1) is $o(S)$ as well. The bound leaves open the possibility that all these dimensions are small.

The proof also applies to $g_i=\alpha^i$ in the additive group $\mathbb Z[\alpha]$ for an algebraic unit $\alpha$. Use the centered readings of all additive characters in turns and average over their character torus in $F$. In both settings denote the original additive group by $A$.

## Return probabilities with polynomial conditions

Fix constants $C\ge1$ and $c>0$ from the common recurrence theorem so that $d_B\le CS$ for $B\le c/s$. Choose

~~~math
        K=10C,\qquad b_0=\min\{c,1/(1000(4+2K))\},
                   \qquad \gamma=b_0/4 .
~~~

Take $s$ small enough that the theorem applies, $s\le1/100$, $Cs\le1/4$ and $`B_*\ge1`$. Put $B_j'=2^{-j}b_0/s$ and let $G_j$ be the least common polynomial at cutoff $B_j'$, of degree $d_j'=d_{B_j'}$. These are nested, with $G_{j+1}\mid G_j$. Write $D=d_0'$ and $N=n-D$. In particular $N\ge3n/4$.

On the first $N$ sites let $W_i$ be the sum of a Poisson number of independent fair signs, with mean number of signs $t$ at each site and independence across sites. Write $W(T)=\sum_{i<N}W_i T^i$. Denote by $P_j(t)$ the negative log probability of the joint event

~~~math
               \sum_{i\lt N}W_i g_i=0\ \text{in }A,\qquad G_j\mid W(T).
~~~

Write $P_\emptyset(t)$ when only the group condition is applied. In particular

~~~math
                 P_0(4s)\ge F(4s)-8sD,\qquad
                 P_\emptyset(t)\le C_{\rm bin}\quad(0\le t\le1/2).              \tag{3}
~~~

Indeed the Fourier integral for an ordinary return is the mean of $\exp(-t\sum_i(1-\cos\theta_i))$, with $\theta_i$ the character angles in radians. Removing $D$ sites changes its negative logarithm by at most $2tD$. For the second assertion each exponential factor dominates $1-t+t\cos\theta_i\ge(1+\cos\theta_i)/2\ge0$. Restoring the omitted factors of $(1+\cos\theta_i)/2$ can only decrease the product, which then integrates to the collision probability of two independent fair binary sums.

## The increase for a fixed polynomial

Write $d=d_j'>0$, $q=\lfloor N/d\rfloor$. We claim that for $u>0$,

~~~math
         P_j(2t+u)-P_j(t)\ \ge
                 \ \frac d2\left(\ln2-\ln(1+e^{-4uq})\right).             \tag{4}
~~~

For $d=0$ use nonnegativity of the increment. Use as extra columns $v_i\in\mathbb Z^d$ the remainders of $T^i$ modulo $G_j$ in the power basis. Vanishing of the extra sum imposes exactly the polynomial condition. Every $d$ consecutive columns form an integral basis since multiplication by $T$ is invertible over the integers.

On the compact dual of $A\times\mathbb Z^d$ use Haar probability and set $U(Y)=\sum_{i<N}(1-\cos\theta_i(Y))$, now taking angles on the pairs $(g_i,v_i)$. Then $\exp(-P_j(t))=\mathbb E_Y e^{-tU(Y)}$. On two independent characters use the map $(Y,Z)\mapsto(Y+Z,Y-Z)$. It is onto since doubling on each dual factor is onto. Its output consists of two independent Haar characters. Conditional on the output, the preimages differ by adding a common uniform element of order dividing two to both inputs. The cosine addition formula gives

~~~math
               U(Y+Z)+U(Y-Z)\le2(U(Y)+U(Z)).
~~~

In the integral for $\exp(-2P_j(2t+u))$, use this inequality on the part with coefficient $2t$. For the remaining part first fix a preimage and the choice of sign character from the original group. Average over the two-torsion in the extra torus. With $\epsilon$ uniform in $\mathbb F_2^d$ and $\sigma_i=(-1)^{\epsilon\cdot v_i}$ the conditional factor is

~~~math
    e^{-2uN}\mathbb E_\epsilon e^{u\sum_i w_i\sigma_i}
        \le \mathbb E_\epsilon e^{-4u|\{i:\sigma_i=-1\}|}
        \le \left(\frac{1+e^{-4uq}}2\right)^d .
~~~

Here $w_i$ is a signed sum of two cosines, so $|w_i|\le2$. In the exponential series the mean of any product of the $\sigma_i$ is zero or one. Replacing every $w_i$ by two proves the first inequality. For the second, discard the incomplete last block and apply Hölder with exponent $q$ to the $q$ blocks of length $d$. The signs within each block are independent fair signs by the integral basis property. Integrate over the outputs and take negative logarithms to get (4).

## The cost of dropping rows

At any step let $P_{\rm next}$ stand for $P_{j+1}$ or for $P_\emptyset$ if we remove all remaining conditions. Use degree $d_{\rm next}=0$ and polynomial $1$ in the latter case. Put $r=d_j'-d_{\rm next}$. For every $z>0$,

~~~math
     0\le P_j(t)-P_{\rm next}(t)
          \le r\big(\ln\Theta(z)+ztB_j'\big),\qquad
          \Theta(z)=\sum_{a\in\mathbb Z}e^{-za^2}.                      \tag{5}
~~~

By the [row kernel argument](one-real-recurrence-at-energy-inverse-to-the-binary-growth-rate.md#entropy-of-a-real-solution-on-an-interval), vanishing against all length-$`N`$ windows at offsets $0,\ldots,d_j'-1$ of all rows at cutoff $B_j'$ is equivalent, on rational inputs, to divisibility by $G_j$. Indeed applying the input polynomial to each extended sequence gives a solution of that recurrence with $d_j'$ consecutive zeros. The offsets fit because $N+D=n$. Starting with the rational space of multiples of the next polynomial, select windows one at a time that strictly shrink this space until its common kernel consists of the multiples of $G_j$. These two spaces differ in dimension by $r$, so at most $r$ windows are needed.

Condition on the next return event, including the original group condition. The readings against the selected windows are integral because each shifted window is the centered reading of a character on the first $N$ sites. Their simultaneous vanishing is precisely the remaining condition. Zero is their most probable joint value. Indeed their conditional characteristic function is nonnegative, as inserting arbitrary real phases in the Fourier integral for the next return still gives a positive exponential integrand. Fourier inversion gives the assertion.

Each chosen window $v$ satisfies $`\|v\|^2\le B_j'`$. Given the next return, the second moment of $v\cdot W$ is at most $`t\|v\|^2`$. Add $\tau v_i$ to the angles in the integral for that return. Taking the negative second derivative at zero inserts the factor

~~~math
                t\sum_i v_i^2\cos\theta_i
                    -t^2\left(\sum_i v_i\sin\theta_i\right)^2
                     \le t\|v\|^2 .
~~~

Divide by the return probability. Comparison with independent discrete Gaussian weights proportional to $e^{-za^2}$ now bounds the joint conditional entropy by the right side of (5). The negative logarithm of the largest mass is at most this entropy. This proves (5), paying for each dimension only at its removal.

## Summing the increments

Put $t_0=4s$ and $t_{j+1}=2t_j+K(j+1)s$. Then

~~~math
               2^j s\le t_j\le(4+2K)2^j s
~~~

by summing $\sum_{i\ge1}i2^{-i}=2$. Let $J$ be the last $j\ge0$ with $t_{j+1}\le1/2$, which exists for sufficiently small $s$. In (4) use $u=K(j+1)s$. For $d=d_j'>0$ we have $q\ge n/(2d)$, so $4uq\ge20(j+1)$. Thus over $0\le j\le J$ the total subtracted term in (4) is at most $D\sum_{j\ge0}e^{-20(j+1)}/2<D/1000$ when $D>0$.

After each increase from $t_j$ to $t_{j+1}$, apply (5) at $t_{j+1}$, dropping all remaining rows at $j=J$. We have $t_{j+1} B_j'\le2(4+2K)b_0\le1/500$. At $z=5$, $\ln\Theta(5)\le2e^{-5}/(1-e^{-15})<0.014$. Since the degree losses sum to $D$, the total cost is at most $0.024D$. With (3) and $8s\le0.08$ this gives

~~~math
           C_{\rm bin}-F(4s)\ge\frac{\ln2}{2}\sum_{j=0}^J d_j'
                                         -\frac{\ln2}{4}D .           \tag{6}
~~~

Finally $B_J'<8(4+2K)b_0<1$ since $t_{J+2}>1/2$. On each interval $[B_{j+1}',B_j']$ the degree is bounded above by $d_j'$. Hence

~~~math
   (\ln2)\sum_{j=0}^J d_j'
       \ge (\ln2)D+\int_1^{B_1'}d_B\,\frac{dB}{B}
       \ge (\ln2)D+(\ln2)d_{B_*}+\int_1^{B_*}d_B\,\frac{dB}{B},
~~~

where $`B_1'=2B_*`$. Substitution into (6) proves (1) even with $C_{\rm bin}-F(4s)$ on the left, including the case $D=0$. Indeed $F$ is nondecreasing.

## A bound at every sparse first crossing

On the original prime cycle let $D_h$ denote the probability of equal sums for a uniform ordered pair of disjoint $h$-element subsets of the positions. Put $`l=\min\{h\ge1:4^hD_h\ge1\}`$ if this set is nonempty. On **any** sequence with $l=o(n)$,

~~~math
       \boxed{\displaystyle S\ge C_{\rm bin}\ge (l-1)\ln4+\frac{\ln2}{2}\,d_{B_*}
                         +\frac12\int_1^{B_*}d_B\,\frac{dB}{B}-o(1).}  \tag{7}
~~~

In particular the extra term concerns a range of growing energy cutoffs on the same input. It need not be comparable to $l$ by anything proved here.

We give the coefficient comparison needed to deduce (7). At every even $j\to\infty$ with $j=o(n)$,

~~~math
          e^{-F(2j/n)}\le (1+o(1))D_{j/2}+O(e^{-j}).                  \tag{8}
~~~

Write $R(a)=|n^{-1}\sum_i e^{2\pi\mathrm i ag_i/p}|$. For uniform $\phi$ on the circle in radians denote by $f_j$ the normalized degree-$`j`$ elementary symmetric polynomial in the numbers $\cos(2\pi ag_i/p+\phi)$. Their absolute mean is $v=R(a)|\cos\psi|$ with $\psi$ a translate of $\phi$. Integration gives

~~~math
             \mathbb E_{a,\phi} f_j=\beta_j D_{j/2},\qquad
             \beta_j=2^{-j}\binom j{j/2}
                       =\mathbb E_\psi|\cos\psi|^j .
~~~

By the [elementary symmetric estimates (6)–(8)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#an-elementary-symmetric-polynomial-at-adjacent-degrees), $f_j\ge-e^{-9j}$ everywhere and for $v\ge1/4$ we have $f_j\ge v^{j(1+Cj/n)}$ for some absolute $C$. Indeed after orienting the list, each successive ratio through $j$ is at least $v-O((j/n)(1-v))$, and $1-v\le-\ln v$.

When $R(a)\ge1/2$, restrict to $|\cos\psi|\ge1/2$ and use the latter bound. The integral of $|\cos\psi|^{j(1+Cj/n)}$ on this region is $(1+o(1))\beta_j$ by the even moment formula, squeezing the exponent between neighboring even integers and using Stirling's formula. As $-\ln R\le(2\ln2)(1-R)$ on this range,

~~~math
     \mathbb E_\phi f_j\ge
             (1-o(1))\beta_j e^{-2j(1-R(a))}-e^{-9j}.
~~~

For $R(a)<1/2$ the exponential is at most $e^{-j}$. The integrand of $e^{-F(2j/n)}$ is at most this same exponential with $R=R(a)$ in both ranges. Averaging proves (8).

Finally $l\to\infty$ by distinctness of the powers, $S=o(n)$ by the [crossing estimate](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#choosing-the-dimension-before-counting), and $S\ge(l\ln4)(1-o(1))$ by the [binary collision lower bound](the-extra-binary-collision-entropy-after-the-first-disjoint-crossing.md#accumulating-the-decrease). Take $j=2(l-1)$. Since $D_{l-1}<2^{-j}$, (8) gives $F(4s)\ge F(2j/n)\ge(l-1)\ln4-o(1)$. Apply the strengthened version of (1).
