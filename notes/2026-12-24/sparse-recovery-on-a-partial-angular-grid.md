# Sparse recovery on a partial angular grid

## Reading the counts

Let $m\ge1$, $`\varnothing\ne B\subseteq\{0,\ldots,m-1\}`$ and $`\sigma=|B|/m`$. For $`0<h<1`$ sufficiently small assume $\sigma\ge h$ and $1\le R\le1/h$. Suppose the available evaluations include

~~~math
 z_b=e^{\mathrm i\theta+2\pi\mathrm i b/m}
          \exp\left(\frac hm(-a_b+\mathrm i v_b)\right),\qquad
        1\le a_b\le2,\qquad |v_b|\le R
                             \qquad(b\in B).                           \tag{1}
~~~

The angle $\theta$ is arbitrary. Take independent Poisson counts $`N_j`$ of mean $t$ at the integers $`0\le j<n`$. Set $`Z=(\sum_jN_jz_b^j)_{b\in B}`$.

**Theorem.** Uniformly in the width $n$, with natural logarithms,

~~~math
 \boxed{\displaystyle
   \mathsf H(N\mid Z)\ll\frac{nt}{\ln^2(1/t)}
   \quad\text{if}\quad
   0\lt t\le T=\frac{h\sigma^5}{\max(R,\sigma^{-1})^3\,\ln^{110}(1/h)} .}   \tag{2}
~~~

We require one point per selected cell. Additional points are unrestricted. For instance at fixed positive density, $R=h^{-1/6+o(1)}$ gives $T=h^{3/2+o(1)}$. With $R$ bounded the sample density can be $h$ divided by a power of its logarithm.

If (1) holds for conjugates of an algebraic unit $\alpha$, the sum at $\alpha$ determines all these readings. Inverses of expanding conjugates also work by reversing the word. For $j\le nT/4$ independent uniform draws among the $n$ positions with replacement, let $N,N'$ be conditionally independent copies of the count vector given the sum of powers at $\alpha$. Then

~~~math
  \mathsf H(N\mid Z_\alpha)\ll j/\ln^2(1/h),\qquad
  \max_{i\lt n}\frac{n}{2j}\mathbb E(N_i-N'_i)^2\ll1/\ln^2(1/h).       \tag{3}
~~~

Here $`Z_\alpha`$ is the sum at $\alpha$. Use [the fixed-size argument](counting-possible-replacements-of-one-sparse-digit-at-once.md#every-position-at-fixed-sample-size) with $t=4j/n$. Its two-layer estimate for posterior variance, translation inside a longer word and conditioning on the total use only the uniform Poisson entropy bound. The same conclusions hold on any reduction where the equalities of these readings lift, in particular at an $n$-bit prime when $`n\ln M(\alpha)+d\ln(2n)<(n-1)\ln2`$ for degree $d$, by bounding the integral norm of a nonzero difference.

The proof first identifies the residues of the occupied positions modulo $m$, together with rough estimates of their times $hj/m$. Knowing the occupied residues lets us resolve each time to one step. This works even with very many occupied positions because the projection used in each test depends only on the counts already disclosed.

## Preparing the grid

Put $L=\ln(1/t)$ and $U=L^4$. We now adjust the parameters of (1), using the same letters for their new values. Divide the interval $[1,2]$ into at most $2L^6$ intervals of length at most $L^{-6}$. Retain a most populated interval and absorb its left endpoint into $h$, dividing all remaining $`a_b,v_b`$ by the endpoint. Then $`1\le a_b\le1+L^{-6}`$.

We can also ensure that, for a small absolute $`c_0>0`$,

~~~math
 \left|\frac1{|B|}\sum_{b\in B}e^{2\pi\mathrm i b r/m}\right|
                  \le 1-c_0\sigma^2\qquad (r\not\equiv0\bmod m).
                                                                         \tag{4}
~~~

In case of failure, the mean squared distance of the phases to the direction of their mean is at most $`2c_0\sigma^2`$. For small enough $`c_0`$, an arc of length $\sigma/10$ in turns contains at least $99/100$ of them. The phases are on a grid of order $q=m/\gcd(r,m)\ge2$, each of multiplicity at most $m/q$. Thus $0.99\sigma q\le1+\sigma q/10$, so the arc contains just one phase. Keep its residue class modulo $q$, reduce $m,h$ by a factor $q$, and adjust $\theta$ accordingly. This preserves (1), with density increasing by at least $0.99q$. Iterate until (4) holds.

With the final parameters put

~~~math
       V=\max(R,\sigma^{-1}),\qquad \lambda=t/h .
~~~

We have

~~~math
                 \lambda \sigma^{-5}V^3\le L^{-50}.                   \tag{5}
~~~

Indeed at the original parameters, $T\ge h^9/\ln^{110}(1/h)$, hence $\ln(1/T)\le10\ln(1/h)$ eventually. The original expression is $O(L^{-110})$ by monotonicity of $t\ln^{110}(1/t)$ for sufficiently small $t$. Selecting the radial interval costs at most $(2L^6)^8$, and every reduction by $q$ can only decrease the expression. In particular $h\ge t$ after the changes. We also have $R,\sigma^{-1}\le e^L$, and $h$ is still small.

## The columns at different times

Use the usual complex Hilbert space on $B$. Define

~~~math
 \begin{aligned}
   F_r(u)&=|B|^{-1/2}
    \left(e^{2\pi\mathrm i b r/m}e^{(-a_b+\mathrm i v_b)u}\right)_{b\in B},
    & A(u)&=\|F_r(u)\|,\quad \psi_r(u)=F_r(u)/A(u).
 \end{aligned}
~~~

The column at position $j$ is $`e^{\mathrm i j\theta}F_r(u)`$ with $r=j\bmod m$, $u=hj/m$. We normalize all readings by $`|B|^{1/2}`$. We have $1\le-(\ln A)'\le1+L^{-6}$, and for $0\le u\le U$,

~~~math
 \begin{gathered}
       e^{-u}/2\le A(u)\le e^{-u},\qquad
       \|\psi_r'(u)\|\ll R,
       \\ |\langle\psi_s(u),\psi_r(u)\rangle|\le1-c_1\sigma^2
                                    \quad (s\ne r).
 \end{gathered}                                                       \tag{6}
~~~

For the last bound the normalized squared component weights are at least $`1/(4|B|)`$. Split off one quarter of the uniform law and use (4).

For a unit vector $w$, Fourier orthogonality gives

~~~math
 \sum_r|\langle w,\psi_r(u)\rangle|^2\ll1/\sigma,\qquad
 \sum_r|\langle w,\psi'_r(u)\rangle|^2\ll R^2/\sigma
                         \qquad (0\le u\le U).                        \tag{7}
~~~

Indeed the coordinates in the two modulated vectors are bounded by $`O(1/\sqrt{|B|})`$ and $`O(R/\sqrt{|B|})`$ before modulation. Here and below $r$ ranges over $0,\ldots,m-1$. For the unnormalized columns we also have

~~~math
 \sum_{j:\ hj/m\ge u} |\langle w,F_{j\bmod m}(hj/m)\rangle|^2
                      \ll e^{-2u}/(h\sigma) \qquad(u\ge0).            \tag{8}
~~~

For this estimate group $j=lm+r$. Expand the variation from $lh$ to $lh+rh/m$ in the exponential series. For the term of order $k$, Fourier orthogonality bounds the square root of the sum over $r$ by $e^{-lh}(3Rh)^k/(k!\sqrt\sigma)$. Sum over $k$ using $Rh\le2$, then sum the squares over $l\ge\lfloor u/h\rfloor$.

For each row $r$ there is a subspace $`S_r`$ of dimension $O(RU)$ which contains approximations to $`F_r(u)`$ throughout $[0,U]$. Use the Taylor series in $u$ up to order $\lceil 1000 RU\rceil$ and span its coefficient vectors. For the remainder $`E_r(u)`$,

~~~math
       \sum_r\sup_{0\le u\le U}|\langle w,E_r(u)\rangle|^2
                          \ll U e^{-100U}/\sigma .                    \tag{9}
~~~

Both the remainder and its derivative before modulation have coordinates bounded by $`e^{-60U}/\sqrt{|B|}`$ by the exponential series and factorial bound. Apply Fourier orthogonality at each $u$, then integrate the derivative of the squared scalar product from zero and use $2ab\le a^2+b^2$. All bounds homogeneous in $w$ hold after multiplying the right side by $`\|w\|^2`$.

## Dividing the word and the time interval

Take blocks of $`n_0=\lceil m U/h\rceil`$ sites. It suffices to prove (2) for multiples of $`n_0`$. For any other $n$, concatenate $`n_0`$ independent copies of the length $n$ experiment and apply the estimate at length $`n_0n`$. The joint reading is determined by the separate readings, so its conditional count entropy is at least $`n_0`$ times the desired entropy.

By the chain rule disclose all previous blocks, subtract their contributions and divide each coordinate by its power at the block start. In this suffix the current block has times $`0\le u<U`$. Disclose also the last part of the block with $`U-30L\le u<U`$ and subtract it. The cost is $`O((mL/h)t L)=O(n_0 t/L^2)`$ by the geometric entropy bound. All later blocks, at times at least $U$, contribute an independent noise which we center by its known mean. The undisclosed part of the current block is called the interval below. Its expected count is at most $`n_0 t\asymp m\lambda U`$.

Divide this interval into bins of time width

~~~math
             \Delta=c_2\sigma/V,\qquad \epsilon=\Delta/L^5 ,          \tag{10}
~~~

using a sufficiently small absolute $`c_2`$. Clip at either end. Choose a translate of this partition so the number of sites within $\epsilon$ of any boundary is $`O(n_0/L^4)`$. Indeed averaging a uniform shift bounds the contribution from interior boundaries by $`2n_0/L^5`$, while the two endpoints contribute at most $O(m/h)$. There are $O(U/\Delta)$ bins.

First encode just the counts $`C_{kr}`$ per bin $k$ and row $r$. For each bin use the chain rule with the counts in earlier bins given. Let $P$ project orthogonally onto the sum of $`S_s`$ for rows $s$ occupied in the earlier bins, and $Q=I-P$. The two projections are independent of the counts on the remaining sites. Subtract all earlier contributions whose positions have been disclosed and the conditional mean of the others. Undisclosed positions within each earlier bin and row are uniform given the count.

We give two estimates used in both stages of recovery. For a bin $`J_k`$ and its right endpoint $`u_k`$,

~~~math
  \sum_r \sup_{u\in J_k}\|P\psi_r(u)\|^2
            \ll\frac{\mathop{\mathrm{rank}}P}{\sigma}.                   \tag{11}
~~~

Apply (7) to an orthonormal basis for the range of $P$, starting at $`u_k`$ and integrating the derivative of the squared norms. The derivative costs a factor $O(R\Delta)=O(1)$ by Cauchy–Schwarz. Also $`\mathbb E\mathop{\mathrm{rank}}P\ll m\lambda R U^2`$ since each previously occupied row costs $O(RU)$ dimensions.

Let $Y$ denote the centered residual contributions from the earlier bins and the later blocks. For $w$ with $`\|w\|\le1`$ chosen from the earlier counts,

~~~math
          \mathbb E|\langle Qw,Y\rangle|^2
                     \ll (\lambda/\sigma)e^{-2U}.                    \tag{12}
~~~

Indeed (8) bounds the variance from later blocks. For the earlier bins use the following convention. When the cumulative count in a row first exceeds one, disclose the positions of all occurrences so far in this row and then of each further occurrence as its bin is processed. At any stage this uses only information from completed bins. At most one occurrence per row in the earlier bins then remains uncertain. Conditional on the disclosed counts and repeated positions, those single occurrences are independent and uniform within their indicated row and bin. Since $Qw$ is orthogonal to the Taylor spaces there, (9) bounds their total conditional variance by $O(U e^{-100U}/\sigma)$, absorbed by (12) as $\lambda\ge t/2=e^{-L}/2$.

The extra disclosures cost $O(m(\lambda U)^2 L)$ in entropy. Indeed the expected number of occurrences in rows used at least twice is $O(m(\lambda U)^2)$ by the Poisson factorial moment. Each time index costs at most $\ln(1+U/h)=O(L)$ nats given the row. Counts and bin indices already specify when and how many disclosures to make. This cost is $`O(n_0t/L^2)`$ by (5).

## Locating the occupied rows

For bin $k$ put $`u_*=u_k`$. Subtract the **unconditional** mean of the terms in the interval from the start of this bin onwards, in addition to the centering above. Divide the resulting observation by $`A(u_*)`$ and call it $X$. For row $r$ test

~~~math
        \sup_{u\in J_k}|\langle Q\psi_r(u),X\rangle|\ge1 .            \tag{13}
~~~

Its output, zero or one, estimates $`C_{kr}`$. We force output zero on a bad row, defined for this bin by

~~~math
    \sup_{u\in J_k}\|P\psi_r(u)\|^2>d_0,\qquad
                    d_0=c_3\min(\epsilon,\sigma^4,R^{-2}),
~~~

where $`c_3`$ is a sufficiently small absolute constant. By (11) the expected fraction of bad rows is $`O(\lambda R U^2/(\sigma d_0))`$. We need this bound separately at each row because the actual counts of available sites can depend on the row.

Dominate the random set of rows occupied in earlier bins by independently including each row with probability $1-\exp(-2\lambda U)$. This is possible since every row has at most $U/h+1$ positions and different rows are independent. For this larger set the bad probabilities are identical by cyclic modulation, which carries every $`S_s`$ to its translate, and by (11) they are

~~~math
            O\left(\frac{\lambda R U^2}{\sigma d_0}\right)\ll L^{-5}.
                                                                         \tag{14}
~~~

The larger projection can only increase each lost squared norm. We used (5), $U=L^4$ and $`d_0^{-1}\ll VL^5/\sigma+\sigma^{-4}+R^2`$. Since the earlier rows are independent of the current bin, (14) bounds the fraction of expected counts missed this way.

We analyze a good row conditional on all prior disclosures. Consider one occurrence on a remaining site of the interval at time $y$ in row $s$. Its contribution as a function inside (13) has modulus

~~~math
        \frac{A(y)}{A(u_*)}
                |\langle Q\psi_r(u),\psi_s(y)\rangle| .
~~~

If $s=r$ in the current bin and $`y\le u_*-\epsilon`$, taking $u=y$ gives at least $`e^\epsilon(1-d_0)\ge1+\epsilon/2`$. If $`y\ge u_*+\epsilon`$, the contribution is at most $e^{-\epsilon}\le1-\epsilon/2$. For $s\ne r$ and $`y\le u_*+\epsilon`$, use (6), $`\|\psi_s'\|\ll R`$ and the following distance estimate. Up to multiplication by an arbitrary scalar of absolute value one, two different rows at the same time have distance at least $`\sqrt{2c_1}\sigma`$. Changing one time by at most $2\Delta$ costs $O(R\Delta)$ in distance. Thus the absolute inner product of the unprojected vectors is at most $`1-c_4\sigma^2`$. The projection change costs at most $`\sqrt{d_0}`$, and the amplitude ratio is at most $e^{2\Delta}$. Since $`\Delta\le c_2\sigma^2`$, the contribution in this case is also at most $1-\epsilon/2$. Consequently only sites in row $r$ within $\epsilon$ of the right endpoint can give an ambiguous single occurrence.

Here are details controlling the remaining contributions. Let $`c_j(u)`$ be the complex coefficient of an occurrence at site $j$ inside (13), including its phase, and $`b_j=\sup_{J_k}(|c_j|+\Delta|c_j'|)`$. Then

~~~math
             \sum_j b_j^2\ll 1/(h\sigma).
~~~

Indeed (8) applies with $`w=Q\psi_r(u)`$ at each $u$ and with its first two derivatives of norms $O(R)$ and $O(R^2)$. Integrate the derivatives of $`|c_j|^2`$ and $`\Delta^2|c_j'|^2`$ and use $R\Delta=O(1)$ as in (11). The sum here is over the remaining sites of the interval. Similarly (12), used before taking the supremum and integrated in the same way, bounds the expected squared supremum of the centered earlier and later contributions divided by $`A(u_*)`$ by $O((\lambda/\sigma)e^{-60L})$.

Call an occurrence significant if $`b_j>\tau`$, with $\tau$ a sufficiently small **absolute** constant. Their expected count conditional on the earlier data is $O(\lambda/\sigma)$. Two or more occur with probability $O((\lambda/\sigma)^2)$. Their deterministic centering term is $O(\lambda/(\sigma\tau))=o(\epsilon)$. For the centered sum $W(u)$ on the remaining sites,

~~~math
     \mathbb E\sup_{J_k}|W|^2\ll\lambda/\sigma,\qquad
     \Pr(\sup_{J_k}|W|>1/2)\ll(\lambda/\sigma)^2.                   \tag{15}
~~~

The first estimate follows by integrating the derivative of the squared modulus as above. We prove the second with an elementary truncation argument, uniform in the earlier data.

For each fixed $u$, a real or imaginary part of either $W(u)$ or $\Delta W'(u)$ has log moment generating function at $\pm s$ at most $C s^2 e^{s\tau}\lambda/\sigma$ by the Poisson formula. Put $s=100\ln(\sigma/\lambda)$ and take $`\tau<1/200`$. This bound tends to zero. Use

~~~math
   \sup|W|\le |W(u_*)|+\int_{J_k}|W'(u)|\,du .
~~~

For the integral use Jensen on the average of $`|\Delta W'|`$ with respect to $du/\Delta$, giving the unused mass on a clipped bin value zero. The exponential of $s$ times the modulus of a complex number divided by two is at most the sum of the exponentials at $\pm s$ of its real and imaginary parts. Markov's inequality at threshold $1/4$ for each of the two terms proves (15).

If the earlier and later residual contributes at most $\epsilon/10$, the test is correct when there is no significant occurrence and $W$ stays below $1/2$, or when there is exactly one unambiguous significant occurrence and $W$ stays below $\epsilon/10$. Here we exclude an occurrence at the tested row within $\epsilon$ of the endpoint. By independence of the significant and remaining sites and (15), the probability cost per row and bin apart from that exclusion and bad rows is at most

~~~math
       O\left(\frac{(\lambda/\sigma)^2+(\lambda/\sigma)e^{-60L}}
                     {\epsilon^2}\right).                             \tag{16}
~~~

For count error above one also charge the expected excess in each bin and row. It sums to $O(m(\lambda U)^2)$ by the same factorial moment estimate.

There are $O(mU/\Delta)$ tests. By (5) and (10),

~~~math
          \frac{\lambda}{\sigma^2\Delta\epsilon^2}
             \ll L^{10}\lambda \sigma^{-5} V^3\ll L^{-40}.
~~~

The term with $e^{-60L}$ is negligible since $V,\sigma^{-1}\le e^L$. Equations (14)–(16) and the choice of bin boundaries give total expected absolute count error $`O(n_0 t/L^4)`$. The chain rule therefore bounds the cost of the counts by $`O(n_0 t/L^3)`$ nats. Indeed encode the signed differences from the predictions, using the entropy bound $(1+x)\ln(1+x)-x\ln x+x\ln 2$ for a signed integer of mean absolute value $x$, and average by concavity. The logarithm of the ratio of the number of tests to $`n_0t/L^4`$ is bounded above by $O(L)$.

## Resolving a single position in each row

All repeated rows have now been disclosed. Consider a row $r$ occupied just once, in a known bin. This time let $P$ project onto the Taylor spaces of **all other** occupied rows, and $Q=I-P$. Bound (14) remains valid for this row conditional just on its own counts, by independence and the same domination of the other rows. Disclose the position on a bad row. Otherwise,

~~~math
             \|P\psi_r(u)\|^2\le d_0\qquad(u\text{ in its bin}).
~~~

The function $`\|QF_r(u)\|=A(u)(1-\|P\psi_r(u)\|^2)^{1/2}`$ has logarithmic derivative at most $-1/2$ there. Indeed the derivative of the lost squared norm is $`O(R\sqrt{d_0})`$ by (6), and $`c_3`$ was chosen small enough.

One must avoid measuring a noise norm in dimension $`|B|`$, which is unrestricted. After applying $Q$, project further onto $`Q S_r`$. The norm of the resulting column differs from $`\|QF_r(u)\|`$ by at most $e^{-50U}$ by the Taylor estimate. The possible times in this row differ by at least $h$, so the possible norms in the bin are separated by at least $c h e^{-(U-30L)}$. This uses the derivative bound, (6), $h\ge t$ and the negligible Taylor error.

Subtract the known repeated rows, the conditional means of the other single rows given their bins and the mean of later blocks. In every unit direction in $`Q S_r`$ the residual has conditional variance at most

~~~math
                  O((\lambda/\sigma)e^{-2U})
~~~

by (8) and (9), just as in (12). The directions may be chosen after seeing all the bin counts, since the positions in the remaining rows are still conditionally independent and uniform within their respective bins. Thus the expected squared norm of this projected noise is at most $O(RU(\lambda/\sigma)e^{-2U})$. Choosing the nearest column norm has conditional error probability

~~~math
                 O\left(\frac{RU\lambda}{\sigma h^2}e^{-60L}\right)
                              \ll L^{-5}.
~~~

The chain rule and the binary entropy bound for a decision among at most $1+U/h$ options now give cost $`O(n_0 t/L^3)`$, including bad rows. The expected number of singleton rows is at most $`n_0 t`$. This proves (2) after adding the disclosures and summing over blocks.

## Approximating an evaluation from a cluster

There is a version allowing all available points to have much smaller individual radial displacement than the time scale in (1). Let $S$ be a finite set of distinct points in the open punctured disk, with readings $`Z_S`$. Let

~~~math
            |\mathcal B(z)|=\prod_{s\in S}
                                \left|\frac{s-z}{1-\bar s z}\right|.
~~~

Retain (1) and the range of $t$ in (2), but replace availability of the $`z_b`$ by

~~~math
            \max_{b\in B}|\mathcal B(z_b)|\le e^{-100 L^4},
                                \qquad L=\ln(1/t).                    \tag{17}
~~~

Then the entropy conclusion of (2) holds given $`Z_S`$.

Indeed use the final grid after the changes preceding (5), which is a subset of the original target points. At each block start form the actual suffix readings on $S$ as before. In the Hardy space of square summable Taylor coefficients write $`k_z(w)=(1-\bar z w)^{-1}`$. The orthogonal complement of the span of $`k_s`$ for $s\in S$ is $\mathcal B H^2$, with $\mathcal B$ the finite Blaschke product in (17). This follows by dividing functions vanishing on $S$ by the product, which preserves their boundary norm. Multiplication by $\mathcal B$ is an isometry whose adjoint sends $`k_z`$ to $`\overline{\mathcal B(z)} k_z`$ by evaluation. Thus the squared distance of $`k_z`$ to the span is $`|\mathcal B(z)|^2/(1-|z|^2)`$.

Project $`k_{z_b}`$ onto that span and apply the resulting linear combination to the suffix readings after centering the Poisson counts. Add back the target mean. By independence, the error in this estimate of the normalized reading at $`z_b`$ has mean square at most

~~~math
   \frac{t}{|B|}\frac{|\mathcal B(z_b)|^2}{1-|z_b|^2}
                          \ll (\lambda/\sigma)e^{-200U}.              \tag{18}
~~~

The estimate holds for any finite suffix by restricting the squared distance sum.

Add a small message for this block. For each real and imaginary component of the required correction, divide by $e^{-20U}$ and round randomly to the neighboring integers with probabilities making the rounding unbiased. Use independent randomness conditional on the entire word. Each integer has expected absolute value $O(e^{-80U})$ by (18) and (5). Its entropy is $O(e^{-70U})$ by the signed integer bound. The total is $`O(m e^{-70U})=o(n_0t/L^2)`$. Including independent randomness in a message is valid since adjoining the message can only increase joint conditional entropy.

Use the estimate plus this rounded correction at the start of the block. Conditional on the entire word, the new error is centered with variance at most $2e^{-40U}$ in every unit direction by independence of the roundings. In evaluating the error probabilities one averages over the message, using it only through this corrected observation. In particular the projections and test directions depend just on the indicated count disclosures. The variance from the rounding is absorbed in (12) and in the final bound before the nearest norm decision. The same integrated derivative estimate applies because the additional vector is fixed as the test time varies. This proves the assertion.

## A consequence for many thin roots

As an example let $\alpha$ be a nontorsion algebraic unit of small log Mahler measure $H$. Put $\delta=1/100$. Suppose there is an integer $m\ge1$ and at least $m H^\delta$ cells $b$ modulo $m$ with the following properties. In each such cell there is a center angle within $H^{5/6-1/1000}/m$ radians of $2\pi b/m$. At distances at most $H^{1+2\delta}/m$ from this center there are contracting conjugates $s$, with

~~~math
       \sum_s(-\ln|s|)\ge H^{1+\delta}/m,\qquad
                    m(-\ln|s|)\le H^{1+2\delta}
~~~

for the roots used. The roots in different cells are automatically distinct for sufficiently small $H$. Then the conditional count entropy given the sum at $\alpha$ is $O(nt/\ln^2(1/H))$ for $`0<t\le H^{1.64}`$. The conclusion also holds with inverse expanding conjugates.

Indeed use target points of absolute value $e^{-h/m}$ at the center angles, with $h=H^{1+2\delta}$. They satisfy (1) with $R=H^{5/6-1/1000}/h$. Then $T\ge H^{1.633}/\ln^{110}(1/h)>H^{1.64}$. For each selected root $s$ in the cell,

~~~math
     1-\left|\frac{s-z_b}{1-\bar s z_b}\right|^2
        =\frac{(1-|s|^2)(1-|z_b|^2)}{|1-\bar s z_b|^2}
        \gg \frac{m(-\ln|s|)}{h}.
~~~

Multiplication gives $`|\mathcal B(z_b)|\le\exp(-c H^{-\delta})`$. This implies (17) for $H^2\le t\le H^{1.64}$. For smaller $t$ use [unconditional sparse recovery (2)](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#how-many-occurrences-the-sum-determines).

This leaves open a uniform estimate with the same exponent. Total mass over a considerably wider arc need not give the approximation (17) by this argument.
