# Entropy and Gaussian tests for additive expansion

The maximum over additive test sets has an exact entropy formula, including arbitrary dependence of a chosen translate on the input. A second estimate gives a positive rate if noisy binary words admit few competitors. The estimate works simultaneously on all masks and in every order of revealing the digits. Passing to large integer alphabets gives a lattice inequality with an explicit finite approximation error.

## An exact maximum over probability laws

For nonempty $T,C$ in a finite abelian group $G$ put

~~~math
  \lambda(T,C)=\max_{\varnothing\ne W\subseteq G}
                    \frac{|W+T|}{|W+C|},\qquad
  E_C(\mu)=\max_{X\sim\mu,\ U\in C}\mathsf H(X+U).
~~~

The maximum defining $`E_C`$ allows every joint law with the stated marginal and support. Entropies use natural logarithms. Then

~~~math
        \boxed{\displaystyle
       \ln\lambda(T,C)=\max_\mu\big(E_T(\mu)-E_C(\mu)\big).}           \tag{1}
~~~

Indeed $\lambda(T^N,C^N)=\lambda(T,C)^N$ on the product group. Replace the coordinates of $C^N$ one at a time and apply the one-coordinate inequality on each fiber, with all other summands already added. A product of maximizing tests gives equality.

For a rational law $\mu$ on $G$, let $`W_N`$ consist of words with each symbol $g$ appearing $N\mu(g)$ times, along multiples of a common denominator. Then

~~~math
               \lim_N\frac1N\ln|W_N+C^N|=E_C(\mu).
~~~

In fact the empirical joint counts of input and translate have polynomially many possibilities in $N$. Each choice gives the entire set of output words of the corresponding empirical law by coordinate permutations. Its log size is $N$ times the entropy of that law up to $`O_G(\ln(N+1))`$ by multinomial counting. Round the conditional counts in each row with the row total fixed to approximate any allowed joint law. This proves the limit. Apply the product bound with both summands, then extend by continuity, since the maximization is over a fixed compact set of conditional laws. Finally take a uniform output on a maximizing $W+T$ and choose one representation $X+U$ with $X\in W$ for each output. For this input law $`E_T=\ln|W+T|`$ and $`E_C\le\ln|W+C|`$. This proves (1).

In the [prime cycle problem (1)](the-cost-of-expansion-against-every-additive-test-set.md#the-finite-maximum-and-minimum) take $R=x^m$, $`A_m(x)=\sum_{j<m}\{0,x^j\}`$ and $`T=RC+A_m(x)`$. Write $\lambda=\lambda(T,C)$. In particular the sharp one-step bound for $Y=R^{-1}(X+B)$ is

~~~math
                E_C(\mathcal L(Y))\le E_C(\mathcal L(X))+\ln\lambda
                     \qquad (B\in A_m(x)).
~~~

Here $\mathcal L$ denotes the law. Indeed maximizing the left side over choices of $B$ gives $`E_T(\mathcal L(X))`$ by lifting each selected element of $T$ to a representation in $`RC+A_m(x)`$. The bound iterates even for choices depending on the entire past.

One can replace the chosen final translate by independent uniform noise at a cost paid just once. For $`U_C`$ independent uniform on $C$,

~~~math
    \mathsf H(X+U_C)\le E_C(\mathcal L(X))
      \le \mathsf H(X+U_C)+\ln(|C-C|/|C|).
~~~

Indeed take any allowed choice $V$ given $X$, independently of $`U_C`$ conditional on $X$. The pair $`X+U_C,V-U_C`$ gives $X+V$ and has conditional entropy at least $`\ln|C|`$ given $X+V$, by conditioning further on $X,V$. Bound the entropy of the pair by the sum of its marginal entropies. Therefore for $Y=R^{-q}(X+B)$ with any choice of $`B\in A_{qm}(x)`$,

~~~math
       \mathsf H(Y+U_C)\le \mathsf H(X+U_C)+q\ln\lambda+\ln K ,
                    \qquad K=|C-C|/|C|.
~~~

Here the noise is independent of the signal and all choices. Use the iterated bound on $`E_C`$ after decomposing $B$ into blocks.

## A bound on all the gains from observing noisy digits

Let $\alpha$ be a degree $d$ algebraic unit and $H=\ln M(\alpha)$. Write $A$ for multiplication by $\alpha$ on any selection of its real lines and complex planes, using both real coordinates on each selected plane. Its positive and negative log singular values each have total magnitude at most $H$. Choose any unit vector $u$ there and put $`v_i=A^i u`$. For the full set of embeddings one natural choice is the vector of ones with the real coordinates weighted by $1/\sqrt d$ and the complex coordinates by $\sqrt{2/d}$.

Take any $`I\subseteq\{0,\ldots,n-1\}`$, independent finitely supported real digits $`B_i`$, independent standard Gaussian noise $Z$ in the selected space and $s>0$. Observe

~~~math
           Y=\sum_{i\in I} v_i B_i+sZ .
~~~

Reveal the digits in any fixed order. Let $`P_i`$ be the digits preceding $i$ in this order. With a fresh standard scalar Gaussian $G$ put

~~~math
           \delta_i=\mathsf I(B_i;Y\mid P_i)-\mathsf I(B_i;B_i+sG).
~~~

The following estimates control the positive and negative parts separately,

~~~math
 \boxed{\begin{aligned}
           \sum_{i\in I}(\delta_i)_+&\le nH,
           \\ \sum_{i\in I}(-\delta_i)_+&\le nH-\ln V_I,\qquad
           V_I=\sqrt{\det(\langle v_i,v_j\rangle)_{i,j\in I}} .
 \end{aligned}}                                                       \tag{2}
~~~

Only the second inequality needs linear independence of the columns. In particular with all embeddings and all weights nonzero it applies to every mask through width $d$. The first inequality has no width restriction.

For the proof write $h$ for differential entropy. For any finite random vector $X$ independent of $Z$,

~~~math
                  h(AX+sZ)\le h(X+sZ)+H.
~~~

Indeed enlarge the noise on the left to have covariance $s^2\max(1,AA^{\mathsf T})$, taking the maximum spectrally. This only increases entropy by independent addition. Pulling back by $A$ gives noise of standard deviations $s\max(1,\sigma^{-1})$ at the singular values $\sigma$ of $A$. Its mutual information with the signal in the additive channel is at most the original one by data processing. The log Jacobian from $A$ plus the noise entropy increase is $`\sum_\sigma\ln\max(1,\sigma)\le H`$.

Build the sum in decreasing order of the exponents by multiplication by $A$ and addition of a fresh digit, putting zero at absent sites. The new contribution to differential entropy from adding $`u B_i`$ is at most $`\mathsf I(B_i;B_i+sG)`$ by conditioning on the previous signal, independent of $`B_i`$. Consequently $`\sum_i\delta_i\le nH`$ by the chain rule. For any selected subset of digits condition also on every omitted digit at each reveal. This can only increase the information obtained for each retained digit, by independence. The resulting observation has the same noise and just the selected signal after subtraction. Applying the sum bound to the positive subset proves the first line of (2).

For the second line let $`q_i`$ be the distance from $`v_i`$ to the span of the later columns in the reveal order. Subtract earlier signals and project orthogonally off the later columns. This gives information at least $`\mathsf I(B_i;q_i B_i+sG)`$. Therefore $`(-\delta_i)_+\le(-\ln q_i)_+`$ by enlarging Gaussian noise as above. The product of all $`q_i`$ is $`V_I`$. For any subset $J$ the product over $J$ is at most $`V_J`$ by deleting the other columns from the projections. Finally $`V_J\le e^{nH}`$ since multiplying any parallelepiped by $A$ increases its volume by at most the product of singular values above one, and adjoining a unit vector increases the volume by at most a factor one. Use the same decreasing order construction. Applying this to $`J=\{i:q_i>1\}`$ proves the second line.

## A sufficient separation estimate for ordinary words

For fair bits put $`h_s=\mathsf H(B\mid B+sG)>0`$. Let $`S_b=\sum_{i\in I}v_i b_i`$ for each binary word on $I$. Define the finite sum

~~~math
   F_s(I)=
       \sum_{a\in\{-1,0,1\}^I}
        2^{-|\mathrm{supp}(a)|}\exp\left(-\frac{\|\sum_i v_i a_i\|^2}{8s^2}\right).
~~~

Then

~~~math
 \boxed{\displaystyle
        nH\ge |I|h_s-\mathsf H((B_i)_{i\in I}\mid Y)
                     \ge |I|h_s-2\ln F_s(I).}                         \tag{3}
~~~

The first inequality is (2). Given the true word $b$, the negative log posterior at $Y$ is the logarithm of the sum of the likelihood ratios over $b'$. Bound this by twice the log of the sum of their square roots. Average and use Jensen. Integrating the geometric mean of the two Gaussian densities gives $`\exp(-\|S_b-S_{b'}\|^2/(8s^2))`$ by completing the square. Each difference $a$ has $`2^{|I|-|\mathrm{supp}(a)|}`$ ordered representations, giving (3).

For example, at fixed $s>0$, if every retained input has a mask of density at least $\theta>0$ and some choice of the embeddings and $u$ with $`\ln F_s(I)\le |I|h_s/4`$, then $`\ln\lambda\ge m\theta h_s/2-e^{-m/2}`$ by [the lifted lower bound (3) and its iteration](the-cost-of-expansion-against-every-additive-test-set.md#lifting-the-maximum). The choice of $n$ in (2) and (3) is independent of the prime bit length. No such uniform separation has been established.

## Large digits and reduction modulo the column lattice

For independent columns let $`\Gamma=\sum_{i\in I}\mathbb Z v_i`$ in its own Euclidean span. Project the Gaussian to this span, continuing to denote it by $Z$. Write

~~~math
             sZ=V(U+J),\qquad U\in[0,1)^{|I|},\quad J\in\mathbb Z^{|I|},
             \qquad V e_i=v_i,
             \qquad L_s(\Gamma)=\mathsf H(J\mid U).
~~~

This is the discrete uncertainty about the lattice translate after observing the residue. For independent uniform digits $`B_i`$ in $`\{0,\ldots,Q-1\}`$ the exact identity is

~~~math
      L_s(\Gamma)-\mathsf H((B_i)\mid Y)
                   =\mathsf H(J+B\mid U)-|I|\ln Q .
~~~

Indeed the observation gives exactly $U$ and $J+B$ in these coordinates. The right side is nonnegative by conditioning on $J$. It is bounded above by the entropy of the integer vector $W=\lfloor(J+B)/Q\rfloor$, since the remainder has at most $`Q^{|I|}`$ values. In particular this bound is at most

~~~math
  \sum_i\big((1+a_i)\ln(1+a_i)-a_i\ln a_i+a_i\ln2\big),\qquad
                 a_i=\mathbb E|J_i|/Q .
~~~

In fact $`\mathbb E|W_i|=a_i`$ by division with uniform remainder, even at negative $`J_i`$. For nonnegative integers with given mean the geometric law maximizes entropy, by nonnegativity of relative entropy, and the sign costs at most $`\Pr(W_i\ne0)\ln2`$. This tends to zero at fixed columns without truncating Gaussian tails.

Apply this also in dimension one and take the limit of the signed sum in (2). We obtain

~~~math
           |I|L_s(\mathbb Z)-nH
              \le L_s(\Gamma)
              \le |I|L_s(\mathbb Z)+nH-\ln V_I.                     \tag{4}
~~~

In particular the scalar comparison is exact for an orthonormal family. For the full power basis a small discriminant can make the left side much weaker. Indeed the entropy of the Gaussian residue on a fundamental parallelepiped is at most $`\ln V_I`$, so

~~~math
             L_s(\Gamma)\ge \frac{|I|}{2}\ln(2\pi e s^2)-\ln V_I.
~~~

This is why (3) uses bounded differences and allows masks shorter than the full degree. The uniform positive exponent is still open.

## A finite Gaussian sum on the expanding embeddings alone

The same sum as in (3) gives an equivalence by a direct comparison of collision probabilities. This avoids the factor two on the logarithm. Return to independent fair bits. Use independent copies $X,X'$ and put

~~~math
          C_s(X)=\mathbb E\exp(-\|X-X'\|^2/(4s^2)).
~~~

Then for every $I$ and $s>0$,

~~~math
  \boxed{\displaystyle
      |I|\ln2-\ln F_{s/\sqrt2}(I)
           =-\ln C_s\left(\sum_{i\in I}v_i B_i\right)
                  \le nH+\frac{|I|}{8s^2}.}                          \tag{5}
~~~

To see the cost of multiplication, increase each singular value of $A$ below one to one, obtaining a map $`A_+`$. This only decreases the kernel. If $G$ is a centered isotropic Gaussian with covariance $(2s^2)^{-1}I$ then $`C_s(X)=\mathbb E_G|\mathbb E_X e^{i\langle G,X\rangle}|^2`$. The density of $`A_+^{\mathsf T}G`$ dominates the original density times $`|\det A_+|^{-1}\ge e^{-H}`$ since its covariance is larger. Thus $`C_s(AX)\ge e^{-H}C_s(X)`$. To add an independent fair digit $u B$, average over the digit difference. For any previous difference the two opposite shifts contribute a hyperbolic cosine factor at least one. Hence

~~~math
       C_s(X+u B)\ge\frac{1+e^{-1/(4s^2)}}2 C_s(X)
                         \ge e^{-1/(8s^2)} C_s(X).
~~~

Iterate in decreasing order as before to prove (5). Its equality is just the count of ordered pairs with a given difference.

Now take $n=d^2$, $`I=\{0,\ldots,n-1\}`$ and $s=d$. Use **only** the embeddings of modulus greater than one. Their real dimension $r$ is positive for a nontorsion algebraic unit. Weight the ones vector by $1/\sqrt r$ on lines and $\sqrt{2/r}$ on planes. Write

~~~math
       g(\alpha)=\ln2-\frac1n\ln F_{d/\sqrt2}(I).
~~~

Let $`R_n`$ denote the negative log probability of exact equality of two independent fair sums of length $n$ at $\alpha$. We have

~~~math
     \boxed{\displaystyle
        \frac{R_n}{n}-O\left(\frac{\ln d}d\right)
                \le g(\alpha)\le
              \min\left(\frac{R_n}{n}, H+\frac1{8d^2}\right).}          \tag{6}
~~~

Indeed two distinct sums have difference a nonzero algebraic integer. Its absolute norm is at least one, and each omitted embedding has modulus at most $n$ on that difference. The arithmetic-geometric mean inequality on the retained embeddings gives Euclidean separation at least $\rho=n^{-(d-r)/r}$ in the weighted coordinates. For any one output, at most $(1+2L/\rho)^r$ outputs lie within distance $L$ by packing disjoint balls of radius $\rho/2$. The sum of the kernel over any row of the output matrix is at most

~~~math
         \sum_{j\ge0}e^{-j^2/4}(1+2(j+1)d/\rho)^r
                      \le \exp(O(d\ln d)).
~~~

For the last inequality factor out $(1+2d/\rho)^r$ and bound $(j+1)^r e^{-j^2/8}$ by $\exp(O(r\ln(2r)))$. For the actual probabilities $`p_a,p_b`$ of two outputs use $`2p_a p_b\le p_a^2+p_b^2`$ and sum the row bound. The diagonal gives the lower bound $`e^{-R_n}`$ for $`C_d`$, proving (6).

The [binary atom comparison in the proof of (2)](one-graph-at-each-strict-degree-record.md#what-the-gcd-costs-in-the-original-graph) gives $`R_n/n\ge \min(H,\ln\sqrt2)/48`$. Thus a positive lower bound for $g(\alpha)$ over nontorsion algebraic units at all sufficiently large degrees is **equivalent** to a uniform positive bound on $H$. Bounded degrees have a positive minimum by finiteness at bounded measure. The same test can be restricted to sources of small measure, for which the [weighted atom estimate (1)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) gives the sharper $`R_n/n\ge(1-O(e^{-c/H}))H`$. The lower bound independent of degree remains open.
