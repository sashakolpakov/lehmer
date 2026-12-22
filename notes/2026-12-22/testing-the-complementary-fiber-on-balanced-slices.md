# Testing the complementary fiber on balanced slices

The [Boolean degree criterion](the-probability-of-bisecting-every-class-of-an-equal-partition.md#an-equivalent-order-of-vanishing-over-two-elements) uses the indicator of zero sums **and** zero signed counts. Here we allow the counts to be imposed for free. We also allow new exact balances after seeing a solution. Even then every accepting sequence of low-degree tests leaves many distinct wrong outputs. The bound applies to integer recurrences tested one binary digit at a time. For full congruence tests, [the count at every modulus](#exponentially-deep-congruences-at-the-zero-target) is sharp in the exponent.

## Partitions and outputs

Use the [long factorial widths](the-probability-of-bisecting-every-class-of-an-equal-partition.md#the-threshold-for-existence) of nontorsion algebraic units $\alpha$ of log measure $H\to0$, with no torsion quotient of distinct conjugates. Require $qH\to\ln2$ and $k=n/q$ even, and take a uniform partition of the $n$ sites into $q$ labelled classes $`A_j`$ of size $k$. We use $qd\ln(6n)=o(n)$, where $d$ is the degree of the unit, as guaranteed on these widths. We work at the unit or at a reduction $x$ to an $n$-bit prime, writing $z$ for the multiplier. Put

~~~math
           Y(\sigma)=\left(\sum_{i\in A_j}\sigma_i z^i\right)_{j=1}^q
                \qquad(\sigma_i\in\{-1,1\}).
~~~

A successful signing has $Y=0$ and signed count zero in each class. We use **only** $Y$ as the output, even for signings with nonzero counts. Define

~~~math
       B=\#\{\sigma:Y(\sigma)=0\},\qquad
       2^h=\max_y\#\{\sigma:Y(\sigma)=y\}.
~~~

With probability $e^{-o(n)}$ the partition admits a successful signing and satisfies

~~~math
                        \log_2 B=o(n),\qquad h=o(n).                 \tag{1}
~~~

In fact both bounds hold with conditional probability tending to one given success. All adaptive bounds below hold on every such partition, simultaneously for every choice of the frozen signs, additional balances and tests described there.

## An adaptive test at a prescribed solution

Fix **any** successful signing. Freeze any of its signs, leaving $m$ free sites. On $a$ of those sites form disjoint groups of even sizes $`b_1,\ldots,b_g`$ and impose signed count zero in each group. The groups can be chosen arbitrarily subject to the given signing satisfying these balances. Put

~~~math
           \Delta=\sum_{j=1}^g\log_2(b_j+1),\qquad
           d_*=m-a/2.
~~~

For $g=o(n)$ we have $\Delta=o(n)$ by concavity, even if some groups are small. The remaining $m-a$ sites are unconstrained.

On this domain let an adaptive procedure ask polynomial questions in the bits $`(1+\sigma_i)/2`$ over any one field. A question costs $d$ if the indicator of the received answer is represented on the domain by a polynomial of total degree at most $d$. The questions and their degrees can depend on previous answers. Stop at any point on the transcript of the given solution. Write $D$ for the total cost. Put

~~~math
                    L=D+\min(D,a/2).
~~~

**Theorem.** For every partition, the signings giving the same transcript include at least

~~~math
      \boxed{\begin{aligned}
           &2^{m-L-\Delta} &&\text{distinct signings},
           \\ &2^{m-L-\Delta-h} &&\text{distinct values of }Y .
      \end{aligned}}                                                \tag{2}
~~~

Only one of these values can be zero. If the transcript forces $Y=0$, then even without using $h$,

~~~math
                       \boxed{D\ge d_*-\log_2 B.}                   \tag{3}
~~~

This is within $o(n)$ of sharp on (1). One can isolate the signing by querying all unrestricted bits and the bits at the plus positions of each balanced group, at cost exactly $`d_*`$. In particular, on the product of the original middle slices the minimum degree of a polynomial representing the zero-output indicator is $n/2-o(n)$ over **every** field. The degree is at most $n/2$ since each point indicator is the product of its plus bits there. On the entire cube, after dropping every count condition, the corresponding degree is $n-o(n)$. Both conclusions hold on the same partitions.

## A support bound on the slices

Take the product of the polynomial indicators on the transcript. It has degree at most $D$ and equals one at the given solution. It is the indicator of the transcript because, as long as all earlier answers agree, the next question is exactly the one on this path.

For any nonzero polynomial function of degree at most $D$ on this domain, first make its representative multilinear on bits. If the function is constant, its support is the entire domain. Otherwise there is either a single unrestricted bit flip or a swap of a zero and a one within a group which changes its value somewhere. These moves connect the domain.

In the first case take the difference of the two restrictions at that bit. In the second case take the difference of restrictions at the two swapped sites with values $(0,1)$ and $(1,0)$. The difference is nonzero, of degree at most $D-1$, since every term independent of the changed bits cancels. In the swap case what remains of that group is again a middle slice. Every support point of the difference gives at least one distinct support point of the original function by restoring the chosen bits. These arguments apply in characteristic two as well.

Iterate until a nonzero constant remains, using $e$ flips and $f$ swaps with $e+f\le D$, $f\le a/2$. The remaining domain has $m-e-2f$ sites. Its size is at least $2^{m-e-2f-\Delta}$ by the middle binomial coefficient bound. This gives the first line of (2). It also has size at least $`2^{d_*-e-f}`$, since each remaining pair of positions in a balanced group can independently receive opposite signs. If the transcript forces $Y=0$, this proves (3).

Each output has at most $2^h$ preimages even on the full cube. Thus the second line of (2) follows from the first, uniformly over all choices of frozen signs.

## What a binary carry can exclude

Take an integer affine form $U$ in the bits. The answer to a question asking its residue modulo $2^r$ costs at most $2^r-1$ over $`\mathbb F_2`$. Indeed digit $j$ of $U$ is $`[X^{2^j}]\big(1+X\big)^U`$ modulo two. For negative inputs this follows too by replacing the integer by a congruent nonnegative one modulo $2^{j+1}$ in the truncated series. Each affine term $`c_i b_i`$ in the exponent contributes a factor

~~~math
                       1+b_i\big((1+X)^{c_i}-1\big).
~~~

Its coefficient of positive bit degree starts at order at least one in $X$. Hence digit $j$ has degree at most $2^j$. Multiplying the indicators of the specified digits proves the assertion. Querying individual digits, possibly out of order, costs at most the sum of their weights $2^j$ instead. The coefficients can have any magnitude and can be chosen after earlier answers.

For the actual recurrence let $P$ be the monic minimal polynomial of $\alpha$, of degree $d$. Use the integer coefficients of the remainders of $X^i$ modulo $P$ as columns. The power basis identifies these with $\alpha^i$ in $O=\mathbb Z[\alpha]$. Given the original balances, test whether the binary plus sum on each class agrees modulo $2^r O$ with that of the given solution. The latter sum is exactly half the full class sum. The cost is bounded by

~~~math
                            D=qd(2^r-1).
~~~

The solutions of the test have $Y(\sigma)\in (2^{r+1}O)^q$ at the unit. Applying (2) on the original middle slices gives, on the partitions in (1),

~~~math
       \boxed{\displaystyle
         \#\{Y(\sigma): \sigma\text{ balanced in each class},
                         \ Y(\sigma)\in(2^{r+1}O)^q\}
                  \ge 2^{\,n-2qd(2^r-1)-o(n)}.}                    \tag{4}
~~~

For example the dyadic modulus $2^r$ can be taken up to $k/(4d)$, giving at least $2^{n/2-o(n)}$ distinct outputs passing every test, only one of which is zero. This modulus tends to infinity on the stated widths. By (3), even adaptive residue questions on arbitrary integer combinations across the classes cannot force zero unless their total weight $\sum (2^r-1)$ is at least $n/2-o(n)$. The count in (4) uses the divisibility condition before reduction. The resulting outputs remain distinct after reduction to the odd prime.

## Exponentially deep congruences at the zero target

There is a stronger conclusion if the tests use only the output and belong to a family of subexponential size. Put $M=nH$. For a list of positive integers $`s=(s_1,\ldots,s_q)`$ let $`\mathcal Y_s`$ be the set of **distinct** outputs at the unit from signings with all signed counts zero and $`Y_j\in s_j O`$ in every class. With conditional probability tending to one given success,

~~~math
             \boxed{\displaystyle
                 \ln|\mathcal Y_s|
                     =\sum_{j=1}^q (M-d\ln s_j)_++o(n)
                      \quad\text{simultaneously for all }s.}         \tag{5}
~~~

The same formula holds for the log number of signings. In particular for every $`0<\gamma<1`$ the modulus $2^{\lfloor\gamma M/(d\ln2)\rfloor}$ in **every** class leaves $2^{(1-\gamma)n+o(n)}$ distinct outputs. Only one output vanishes. The divisibility refers to the lifted sums, and all these outputs remain distinct at the original prime. For a single class any nonzero signed output divisible by $`s_j`$ has absolute norm at least $`s_j^d`$ and at most $n^d e^M$. Thus (5) reaches the leading constant in the modulus at which the norm alone forces vanishing.

We prove this using a general observation. Fix in advance any family of $\exp(o(n))$ homomorphisms $\psi$ from $O^q$ to finite abelian groups $`G_\psi`$, allowing the family to vary with the input unit and width. On the same conditional high-probability set, for every such $\psi$ simultaneously, the number of distinct outputs from balanced signings with $\psi(Y)=0$ is at least

~~~math
                         2^{\,n-o(n)}/|G_\psi|.                       \tag{6}
~~~

In particular a combined test of the zero output from such a family needs at least $n-o(n)$ bits of quotient size to exclude every wrong answer, even on the original middle slices. After seeing the partition one can choose the test within the family. In (3) the degree bound allows the family itself to depend on all labels.

Here is the proof for signings in (6). Erase the labels on a fixed residue class modulo a fixed $l\ge2$, writing $R$ for those positions and $V$ for the visible ones. For any $\epsilon>0$, with conditional probability tending to one **every** successful signing $\sigma$ and every test have at least

~~~math
                 \frac{2^{|V|}e^{-\epsilon n}}{(2n+1)^q |G_\psi|}     \tag{7}
~~~

visible signings giving the same vector of visible signed counts and the same visible value of $\psi$ as $\sigma$. Indeed for each visible label assignment these data have at most $`(2n+1)^q |G_\psi|`$ values. The union of all smaller fibers over all tests has size at most $`2^{|V|}e^{-\epsilon n+o(n)}`$. This is a list based only on the visible labels. By the [prediction bound after erasing a residue class](erasing-part-of-every-class-hides-almost-all-visible-signs.md#a-prediction-bound-even-with-one-prescribed-completion) it cannot contain the visible part of a selected solution with probability bounded away from zero given success. One can select a violating solution whenever one exists, so this proves the assertion for all solutions.

Restore the original signs on $R$. By additivity each replacement counted in (7) satisfies the full balances and the test at zero. Use $q\ln(2n+1)=o(n)$ and take $l$ arbitrarily large and $\epsilon$ arbitrarily small, both fixed before taking the limit. This proves (6) for signings with error $o(n)$ in probability, uniformly over the family. Dividing by the maximum fiber size in (1) proves it for distinct outputs.

For the lower bound in (5) we can truncate all $`s_j`$ above $n e^{M/d}$ to **one** integer just above this cutoff, by the norm test. The number of remaining lists is at most $(2+n e^{M/d})^q=e^{o(n)}$ since $q\ln n=o(n)$, $qM=O(n)$ and $d\to\infty$ by finiteness in bounded degree. Use the visible counting argument with the quotient $`\prod_j O/s_j O`$. There are at most $`s_j^d`$ residues from class $j$, and also at most $2^k$ since a class has at most $k$ visible sites. Thus in (7) use $`\prod_j\min(s_j^d,2^k)`$ instead of the full group size. The resulting lower bound in natural logs is

~~~math
              n\ln2-\sum_j\min(d\ln s_j,k\ln2)-o(n)
                 =\sum_j(M-d\ln s_j)_+-o(n)
~~~

because $`q|M-k\ln2|=o(n)`$.

For the upper bound fix an embedding taking $\alpha$ to $w$. Each output coordinate has modulus at most $`n\max(1,|w|)^n`$. For class $j$ put $`L_j=\min(M,d\ln s_j)`$ and divide each real component of the embedding box into intervals of length $`\max(1,|w|)^{L_j/H}/2`$, using both components for a complex place. Two distinct points of $`s_j O`$ in the same box would have difference of absolute norm strictly less than $`e^{L_j}\le s_j^d`$. The product of the interval counts bounds the number of distinct outputs in that class by $`(6n)^d e^{M-L_j}`$. Multiply over the classes and use $qd\ln(6n)=o(n)$. This proves the other direction in (5), and (1) supplies the same bound for multiplicities.

## Separate tests at the places above two

One may test the divisibility separately at the primes above two, or above any fixed finite set of rational primes. Write $`O_K`$ for the full ring of integers of $K=\mathbb Q(\alpha)$. Replace $`s_j O`$ in the definition of $`\mathcal Y_s`$ by any nonzero ideal $`I_j`$ of $`O_K`$ supported at those primes, and replace $`d\ln s_j`$ on the right of (5) by $`\ln[O_K:I_j]`$. The same simultaneous conclusion holds.

Indeed a nonzero element of $`I_j`$ has absolute norm at least $`[O_K:I_j]`$, so the embedding argument and cutoff at log index $M+d\ln n$ apply unchanged. Above the cutoff simply require equality of visible outputs in that class, with at most $2^k$ possibilities. Below the cutoff each prime ideal exponent is at most $(M+d\ln n)/\ln2$. Unique factorization of ideals and the bound of $d$ primes over each rational prime give at most $\exp(O(qd\ln n))=\exp(o(n))$ lists, including the cutoff options. This permits the same union of lists in (7).

## Proof that the required partitions exist

The [threshold formula (1)](the-probability-of-bisecting-every-class-of-an-equal-partition.md#the-threshold-for-existence) gives probability $e^{-o(n)}$ of success. It remains to bound $h$ there.

For a mask $A$ let $N(A)$ be the maximum number of binary words with the same sum of powers on $A$. The affine change between bits and signs preserves the maximum. Independence of the choices across classes gives

~~~math
                      h=\sum_{j=1}^q\log_2 N(A_j).
~~~

Every summand lies in $[0,k]$. For a uniform class the [largest fiber bound (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) with two digits gives $`\log_2 N(A_j)=o(k)`$ in probability since $k\ln2\sim nH$. Hence $\mathbb E h=o(n)$.

Swapping the labels of two sites changes $h$ by at most two. In fact adjoining a site leaves $N(A)$ between its previous value and twice that value, so replacing one site changes the log by at most one bit. Expose a uniform permutation giving the equal classes. Two choices for the next image can be coupled by a transposition on the remaining choices and that image. Thus the conditional expectation martingale has increments bounded by two. The bounded difference inequality gives $\Pr(h>\mathbb E h+\epsilon n)\le e^{-\epsilon^2 n/8}$. Comparing with the probability of success proves (1) conditionally, with errors tending to zero sufficiently slowly.

Finally all zeros at the unit and all equality tests between two signed output vectors are preserved under the prime reductions. For a difference cancel the common factor two. A nonzero sum with coefficients $0,\pm1$ has absolute norm at most $`n^d e^{nH}<p`$ on these widths. This proves the asserted transfer.

The lower bounds on transcript cost and the simultaneous law (5) leave open whether these partitions can be excluded uniformly.
