# All prime field projections of the lists in a return

## A count with coefficients chosen after sampling

Use the [minimizing pair and notation](the-entropy-of-linear-images-of-return-frequencies.md#a-rank-formula-at-the-prime) on the retained bands under failure of uniform exponential growth. In particular $p$ has bit length $n$, $`g_i=x^i\bmod p`$ and

~~~math
 S=\ln\left|\sum_{i=0}^{n-1}\{0,g_i\}\right|,\qquad s=S/n\to0.
~~~

Take a fixed number $m$ of experiments with $`2r_j/S\to t_j\in(0,1)`$. In each experiment take two lists of $`r_j`$ independent uniform positions with replacement, conditioned on equal sums of the powers. Denote their concatenation by $`J_j`$. Keep the repetitions. Form the sets

~~~math
       U_j=\sum_{i\in J_j}\{-g_i,0,g_i\},\qquad
       U=U_1\times\cdots\times U_m,\qquad T=\sum_j t_j .
~~~

Couple the predicting centers $`\mathcal A=(A_j)_j`$ in any way with their prescribed marginals. Given the centers take the lists with their individual conditional laws, allowing any coupling of the lists. Independently of the lists given the centers take conditionally independent return frequencies $`b_j`$ as in the linked note. For fixed centers $a$, write $`\mathsf H_a`$ for Shannon entropy under this conditional frequency law.

For a rank $k$ matrix $D$ with $m$ columns over $`\mathbb F_p`$ let $N$ have as columns any basis of its right kernel. Use column vectors. With probability tending to one over the lists and centers,

~~~math
 \boxed{\displaystyle
  k\ln p-\mathsf H_{\mathcal A}(Db)
       = TS-\ln|N^{\mathsf T}U|+o(S)
       = \ln\max_z |U\cap(z+\mathop{\mathrm{row}}D)|+o(S).}             \tag{1}
~~~

Here the row space is identified with its transpose. The errors hold **simultaneously for all matrices**, including matrices selected using the realized lists and centers. Entropy at such a matrix uses fresh frequencies, with the matrix held fixed.

For two experiments and every nonzero $\lambda$ the formula reads

~~~math
    \Delta(\lambda)=\ln p-\mathsf H_{\mathcal A}(b_1+\lambda b_2)
        =(t_1+t_2)S-\ln|\lambda U_1-U_2|+o(S).                       \tag{2}
~~~

For every fixed $\delta>0$, with probability tending to one,

~~~math
  \boxed{\displaystyle
    \#\{\lambda\ne0:\Delta(\lambda)\ge\delta S\}
          \le \exp((t_1+t_2-2\delta)S+o(S)).}                        \tag{3}
~~~

In particular for a common center and $`t_1=t_2=t`$, only $\exp(o(S))$ multipliers can retain the full deficit up to $o(S)$.

There is a direct consequence for counts alone. Whenever $`D=D_0(x)\mathop{\mathrm{diag}}(x^{d_j})`$ as in the [rank formula (1)](the-entropy-of-linear-images-of-return-frequencies.md#a-rank-formula-at-the-prime), the maximal fiber in (1) has logarithm $sR+o(S)$ in probability. Indeed take conditional expectations of the information estimate there at fixed centers. For example, for each prescribed sequence of shifts $`|d|=O(n)`$,

~~~math
             \ln|x^d U_1-U_2|=s|A_1\cup(A_2-d)|+o(S).                \tag{4}
~~~

The [simultaneous column estimate](linear-independence-over-the-multipliers-retaining-a-full-deficit.md#simultaneous-ranks-for-all-column-shifts) strengthens (4) to all shifts in any fixed linear range on one event of probability tending to one.

## What holds before choosing a matrix

The [entropy estimate for the inputs](the-entropy-of-linear-images-of-return-frequencies.md#information-in-the-inputs) gives, with probability tending to one over the centers,

~~~math
   \mathsf H_{\mathcal A}(b)=m\ln p-TS+o(S).
~~~

Indeed the unconditioned individual information estimates hold in mean absolute error. Passing to conditional information costs at most twice the center entropy in mean absolute error by the chain rule. Take conditional expectations and sum over the inputs.

With probability tending to one over lists and centers, the conditional frequency law assigns mass $1-o(1)$ to vectors satisfying

~~~math
            \sum_j\sum_{i\in J_j}
                    |\chi_{b_j}(g_i)-\omega(b_j)|^2=o(S).            \tag{5}
~~~

Here $`\chi_b(v)=\exp(2\pi\mathrm i bv/p)`$ and $\omega$ is the mean direction of the phases over all $n$ sites. To see this, the [whole-mask coupling](patterns-of-predicted-positions-in-the-phases-of-a-return.md#coupling-the-whole-masks-by-a-short-prefix) makes the sum of conditional expected squared errors over $`A_j`$ equal to $o(n)$ in mean. For each center at most $o(n)$ of its sites have expected squared error above a slowly vanishing threshold, except on centers of vanishing probability. Any such prescribed exceptional sets, one per center, receive only $o(S)$ slots with high probability. For any fixed $\epsilon>0$ the unconditioned chance of at least $\epsilon S$ hits in a given $o(n)$-set is at most $`2^{2r_j}(o(1))^{\epsilon S}`$. The union over $\exp(o(S))$ centers and division by the [return probability](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#the-return-probability-and-the-common-endpoint) $\exp(-O(S))$ preserve convergence to zero. Only $o(S)$ slots lie outside the center by [prediction](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#a-family-of-sets-in-the-original-prime-cycle). Conditional independence from the lists now gives (5) by Markov's inequality.

For each slot draw a digit which is zero with probability $1/8$ and otherwise is the difference of independent uniform digits from $0,1,2,3$. Its largest atom is $`11/32<e^{-1}`$. Write $Z$ for the vector of sums with these independent digits at fixed lists. By the [scalar and vector estimates (1) and (3)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#the-vector-version), with probability tending to one

~~~math
     \ln|qU|=TS+o(S),\qquad
     \max_z\Pr(Z=z)\le\exp(-TS+o(S))                                 \tag{6}
~~~

for each fixed positive integer $q$, with $qU$ denoting an iterated sumset. The scalar cost at order infinity on the full list is the smaller of one and the digit min-entropy. We may take (6) simultaneously up to a sufficiently slowly increasing cutoff by diagonalization. Fix data satisfying these conclusions, with deterministic vanishing tolerances.

## Counting both sides of a fiber

For any linear map $L$ put $W=LU$. For fixed positive integers $a,c$,

~~~math
     \max_z |\{u\in aU:Lu=z\}|\cdot |cW|\le |(a+c)U|.
~~~

Indeed add one representative per element of $cW$ to a largest fiber. The translates are disjoint. Using also the average fiber size and (6) gives

~~~math
  \ln|cW|=\ln|W|+o(S),\quad
  \ln\max_z|U\cap L^{-1}(z)|=TS-\ln|W|+o(S),\quad
  \max_z\Pr(LZ=z)\le |W|^{-1}e^{o(S)}.                               \tag{7}
~~~

For the last inequality use $Z\in3U$. All these estimates are uniform over $L$.

Put $h=m-k$ and $L=N^{\mathsf T}$. Parametrize each fiber of $D$ by $b^0+Nu$ for $`u\in\mathbb F_p^h`$. The digit characteristic function on the unit circle is

~~~math
           F(z)=\frac18+\frac78\left|\frac{1+z+z^2+z^3}4\right|^2,
        \qquad c_0|1-z|^2\le-\ln F(z)\le C_0|1-z|^2
~~~

for absolute positive constants by continuity and the quadratic expansion at one. Average $`\prod_{j,i\in J_j} F(\overline{\theta_j}\chi_{b_j}(g_i))`$ over this fiber for arbitrary unit phases $`\theta_j`$. Expanding and taking absolute values after averaging bounds the result by $\Pr(LZ=0)$, as only terms with $LZ=0$ survive. Discretize each mean direction to distance $1/n$, at logarithmic cost $`O_m(\ln n)=o(S)`$. By (5) and (7) the number of good inputs on any fiber is at most

~~~math
                        p^h |W|^{-1} e^{o(S)} .                       \tag{8}
~~~

We also need many translations inside the kernel with total squared phase error $o(S)$ relative to one. For $u$ uniform put

~~~math
    P(u)=\prod_j\prod_{i\in J_j} F(\chi_{(Nu)_j}(g_i)).
~~~

For every fixed integer $q\ge1$ the mean of $P^{2q}$ is the collision probability of a sum of $q$ independent copies of $LZ$. By (7) it is at least $`1/|3qW|=|W|^{-1}e^{-o(S)}`$. Where the total squared error exceeds $\epsilon S$, the integrand is at most $`\exp(-2q c_0\epsilon S)`$. Choose $`2q c_0\epsilon>T+1`$ and then let $\epsilon$ decrease sufficiently slowly. Since $P\le1$, there are at least $`p^h|W|^{-1}e^{-o(S)}`$ such translations with error $o(S)$.

Add these translations to one good input per good output. All resulting inputs satisfy (5) with enlarged vanishing tolerance and with the original mean directions allowed as free parameters. The counting argument of (8) on the entire space, with $N$ replaced by the identity, bounds their number by $p^m e^{-TS+o(S)}$. Distinct outputs give disjoint translates, so the good outputs number at most $`p^k |W|e^{-TS+o(S)}`$.

The entropy upper bound follows by revealing success in (5) and using the full $p^k$ possibilities on failure. For the lower bound subtract the log bound (8) from the input entropy, using $p^h$ possible inputs on failure. Each failure correction is $o(S)$ since the savings from the full space are only $O(S)$ and the failure probability is $o(1)$. This proves (1) by (7).

## Counting the exceptional multipliers

Put $`V_j=U_j-U_j`$. For any nonzero product in $`V_1 V_2`$, the number of factorizations is at most $\exp(o(S))$. Here are the details needed for the varying fields.

Use the [fitted unit and degree bound (4)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Write $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, $H=\ln M(\alpha)\sim s$, so $d\ln(4n)=o(S)$. Every member lifts to an algebraic integer in radii $`C n\max(1,|\sigma\alpha|)^n`$ at the embeddings $\sigma$, counting conjugates separately. Product equalities lift exactly since the absolute norm of a nonzero difference of products is at most $`\exp(2nH+O(d\ln n))<p`$. The same holds for individual equalities.

A fixed lifted product has absolute norm at most $\exp(O(S))$. Its principal ideal has at most $\exp(o(S))$ ideal divisors. In fact for fixed $\epsilon>0$, each prime ideal power of exponent $a$ and prime ideal norm $Q\ge2^{1/\epsilon}$ contributes $a+1\le Q^{\epsilon a}$ choices. At smaller norms there are $`O_\epsilon(d)`$ prime ideals, each giving at most $O(1+S)$ choices. Use $d\ln(1+S)=o(S)$ and then let $\epsilon$ tend to zero.

For a fixed ideal the first factors differ by units. Their log absolute values at every embedding lie in $[-O(S),O(S)]$ by the radii and the norm lower bound one. Partition these intervals at mesh $H/(4d)$, using $\exp(O(d\ln n))$ boxes. In one box the quotient has log measure at most $H/4$, hence is torsion by the [degree exclusion](linear-masks-throughout-almost-every-dyadic-band.md#applying-the-construction-uniformly-in-a-band). There are $O(d^2)$ roots of unity in $K$ since $\varphi(l)\ge\sqrt{l/2}$ for an order $l$. This proves the factorization bound.

Let $r(\lambda)$ count the pairs of nonzero differences with $`v_2=\lambda v_1`$, $`v_j\in V_j`$. Cross multiplication, the factorization bound and (6) give

~~~math
            \sum_{\lambda\ne0}r(\lambda)^2
                           \le |V_1||V_2| e^{o(S)}
                           =\exp((t_1+t_2)S+o(S)).
~~~

By (1) a largest fiber of $`\lambda U_1-U_2`$ has size $\exp(\Delta(\lambda)+o(S))$. Subtract one of its pairs from the others to obtain that many pairs of differences up to the loss of one. This proves (3). The estimate restricts the number of exceptional multipliers. It does not force a family violating that restriction or establish uniform exponential growth.
