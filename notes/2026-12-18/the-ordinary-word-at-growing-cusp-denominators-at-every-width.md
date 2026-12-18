# The ordinary word at growing cusp denominators at every width

For a nonzero multiplier $x$ in a prime field, let $H_n$ be the Shannon entropy in nats of the ordinary sum of independent fair bits on $1,x,\ldots,x^{n-1}$. Set $H_0=0$, $b_m=(H_m-H_{m-1})/\ln2$ and

~~~math
 E_n(q)=\prod_{\substack{m\le n\\31\nmid m}}(1-q^m)^{24b_m}.
~~~

Use the logarithm defined in the unit disk and radial values for its log modulus. For every multiple $c$ of 31, there is a set of at least $9\varphi(c)/10$ primitive numerators $h\bmod c$ such that

~~~math
 \left|\ln |E_n(e^{2\pi i h/c})|-\frac{24\ln31}{c\ln2}H_n\right|
                 \ \ll\ (\ln(2c))^2 .                                  \tag{1}
~~~

The set depends only on $c$. Each selected numerator works at every prime, multiplier and width simultaneously. In fact the mean over primitive numerators of the supremum of the left side over all those choices is $O((\ln(2c))^2)$. Earlier angular asymptotics select widths on which entropy per site changes slowly. Here the denominator varies and no width selection is needed. [The entropy product and its level-31 cusp values](reading-ordinary-subset-sum-entropy-at-the-level-31-cusps.md)

For $n=\lceil\log_2 p\rceil$ and $\mathop{\rm ord}_p(x)\ge n$ this gives the positive lower bound

~~~math
 \ln |E_n(e^{2\pi i h/c})|
   \gg \frac{n(\ln\ln n)^2}{c(\ln n)^3}
       \qquad \left(31\mid c,\quad c\le\frac{n}{(\ln n)^5}\right) .       \tag{2}
~~~

It holds uniformly on these same numerators at every sufficiently large prime. In this range the expression in (1) estimates the leading term with relative error tending to zero. In the opposite direction any observed value gives the ordinary support $Y_n(x)$ the lower bound

~~~math
 \ln Y_n(x)\ \ge\ H_n
 \ \ge\frac{c\ln2}{24\ln31}\bigl(\ln |E_n(e^{2\pi i h/c})|-O((\ln(2c))^2)\bigr).
~~~

Thus for $c=o(n/(\ln n)^2)$ a peak of logarithmic height $\gg n/c$ at even one selected numerator gives exponential ordinary growth. The unconditional height in (2) still loses a logarithmic factor to this target.

## Incomplete sums of log sine at the primitive numerators

On $\mathbb Z/c\mathbb Z$ set $f_c(0)=0$ and $f_c(r)=\ln|1-e^{2\pi i r/c}|$ elsewhere. Use normalized discrete Fourier coefficients. They satisfy

~~~math
                        \sum_{k\bmod c}|\widehat f_c(k)|\ll\ln(2c).       \tag{3}
~~~

For $c\ge2$ the values of $\ln|1-\rho e^{2\pi i r/c}|$ with $\rho=e^{-1/c}$ have Fourier one-norm at most $\sum_{j\ge1}\rho^j/j=-\ln(1-\rho)$ by the convergent log series. At zero the change to $f_c$ is $O(\ln(2c))$. At nonzero $r$, write $t=\min(r,c-r)$ for the representative $1\le r\le c-1$. The ratio of squared moduli between the damped and undamped values equals $\rho+(1-\rho)^2/|1-e^{2\pi i r/c}|^2$. Taking half its log costs $O(1/c+1/t^2)$. These errors sum to $O(1)$ over all nonzero residues. Changing one sample by $u$ costs at most $|u|$ in the normalized Fourier one-norm. This proves (3). Take $f_1=0$.

Let $B_c(h)$ be the supremum over $k\ge0$ of the absolute centered partial sums of $f_c(hm)$ over $1\le m\le k$. The centering constant is the period mean. For uniform primitive $h$,

~~~math
                         \mathbb E_h B_c(h)\ll(\ln(2c))^2 .               \tag{4}
~~~

Indeed each nonzero Fourier frequency $j$ contributes at most $|\widehat f_c(j)|/\bigl|\sin(\pi hj/c)\bigr|$ by the geometric sum. With $v=c/\gcd(c,j)$, its reduced phase is uniform over the primitive residues modulo $v$. This follows by surjectivity of the reduction on unit groups. The mean of the inverse sine is $O(\ln(2v))$. To check this, bound it by a constant times $v/\varphi(v)$ times $`\sum_{1\le r\le v,\,(r,v)=1}1/r`$ after symmetry. Expanding the coprimality condition using Möbius inversion and $H_k^{\rm harm}=\ln k+\gamma+O(1/k)$ gives

~~~math
 \sum_{\substack{1\le r\le v\\(r,v)=1}}\frac1r
 =\frac{\varphi(v)}v\left(\ln v+\gamma+
                         \sum_{\ell\mid v,\ \ell\ {\rm prime}}
                                \frac{\ln\ell}{\ell-1}\right)+O(\tau(v)/v).
~~~

The prime sum is at most $\ln v$, and $\tau(v)/\varphi(v)$ is bounded since $\tau(v)\le2\sqrt v$ and $v\le2\varphi(v)^2$. Summing by (3) proves (4).

In a period of length $c$, delete from the sum of $f_c(hm)$ all positions divisible by 31. The deleted part through $k$ is exactly the prefix through $\lfloor k/31\rfloor$ of $f_{c/31}(hm)$. Over a full period the retained sum is $\ln c-\ln(c/31)=\ln31$, from the value at one of $(T^c-1)/(T-1)$, with the empty sum for $c/31=1$. The floor in an incomplete period contributes at most $|\ln(c/31)|/(c/31)$. The primitive numerators reduce uniformly at $c/31$, so the mean of the supremum of the retained centered prefix errors is $O((\ln(2c))^2)$ by (4) applied twice.

The $b_m$ decrease from one and are nonnegative. Indeed the entropy increment is the mutual information of the first bit with the sum, and adjoining the next independent bit is a data-processing operation. Summation by parts against $b_m$ costs at most the supremum of the centered prefix errors. This proves the stated mean bound with the supremum taken even over all nonincreasing weights between zero and one. Markov's inequality gives the simultaneous set of numerators in (1).

## The unconditional height and small arcs

Put $Q=\ln p$, $D=(\ln Q/\ln\ln Q)^3$. The all-prime long-word estimate gives a width $W\ll QD\ln D$ at which the collision entropy is $(1-o(1))Q$ for every eligible multiplier. Shannon entropy dominates collision entropy. Splitting the word into at most $\lceil W/n\rceil$ blocks of at most $n$ positions gives $H_W\le\lceil W/n\rceil H_n$ by independence and invariance under nonzero dilation. Thus $H_n\gg n/(D\ln D)\gg n(\ln\ln n)^2/(\ln n)^3$. Upon substitution in (1), at the largest stated $c$ the main term exceeds the error by a factor $\gg(\ln\ln n)^2$. This proves (2). [All-prime collision estimate at the longer width](../2026-12-16/an-all-prime-width-for-nearly-full-binary-collision-and-peak-entropy.md)

The pointwise lower bound persists on short arcs. If $q=e^{2\pi i h/c}e^{-s}$, $\Re s\ge0$, $|s|\le\epsilon/(nc^2)$, $0<\epsilon\le1$, then replacing the cusp by $q$ costs $O(\epsilon H_n/c)$ in log modulus. The retained $m$ have $c\nmid m$ and $|1-e^{2\pi i hm/c}|\ge4/c$. Each factor changes in log modulus by $O(mc|s|)$, as follows by integration on the segment from 0 to $s$. Sum against $24b_m$. Taking $\epsilon$ small and fixed proves the same lower estimate as (2) on these arcs. The general entropy rate $H_n/n$ still has no positive uniform lower bound proved here.

## Reading support with one representative per sum

The same good numerators also work for the number of distinct sums, including an arbitrary designated subset of the attainable values. Let $A$ be any nonempty set of such values and choose one representing binary string for each. Let $W$ be uniform on the chosen strings. For $0\le m\le n$ write $J_m$ for a uniformly random $m$-element subset of the coordinate positions independent of $W$. Set

~~~math
 S_m=\binom nm^{-1}\sum_{|J|=m} H(W_J),\qquad
 w_m=(S_m-S_{m-1})/\ln2 .
~~~

Then $1\ge w_1\ge\cdots\ge w_n\ge0$, and $\sum w_m=\ln|A|/\ln2$. Indeed the $`m`$th increment is the average conditional entropy of a random coordinate given $m-1$ earlier ones in a random permutation. For a random pair of remaining coordinates, conditioning on the first reduces the entropy of the second. By exchangeability of the coordinate labels in the permutation this compares the consecutive averages. All coordinates are binary, and $S_n=H(W)=\ln|A|$.

Replace $b_m$ by $w_m$ in the definition of the product and denote it by $E_{n,A}$. For exactly the same numerators as in (1),

~~~math
 \ln|E_{n,A}(e^{2\pi i h/c})|
      =\frac{24\ln31}{c\ln2}\ln |A|+O((\ln(2c))^2).
~~~

The error is uniform over all choices of $A$ and of representatives, since (4) was used through a supremum over the weights. In particular, at the same prime, numerator and width, two such products give the log ratio of the two support sizes to error $O(c(\ln(2c))^2)$ after rescaling. Taking all outputs gives the actual ordinary support, while taking the outputs of a mask or a fixed weight slice gives the same estimate there. These conclusions are finite statements.

## Explicit numerators approaching the golden-ratio rotation

At $c=F_{30j}$ one can always use $h=F_{30j-1}$ in (1), with an absolute implied constant, where $F_0=0,F_1=1$ and $F_{k+1}=F_k+F_{k-1}$. This gives a deterministic unbounded sequence of tested angles approaching $(\sqrt5-1)/2$. The divisibility follows from $31\mid F_{30}=832040$ and $F_a\mid F_{ab}$, the latter obtained by induction from the Fibonacci addition formula. Consecutive Fibonacci numbers are coprime. For example, take the largest $F_{30j}\le n/(\ln n)^5$. Successive such denominators have bounded ratio, so they have order $n/(\ln n)^5$. At this single prescribed numerator the actual log height is at least a constant times $(\ln n)^2(\ln\ln n)^2$ at every sufficiently large eligible prime.

Here is a direct discrepancy proof. Put $k=30j$, $\theta=h/c$. For each $2\le i\le k$,
$|\theta-F_{i-1}/F_i|\ll F_i^{-2}$, by telescoping the consecutive differences $1/(F_lF_{l+1})$. For $t=1$ and $t=31$, any block of $F_i$ successive points of the rotation $t\theta$ lies pointwise within $O(t/F_i)$ turns of a translate of the grid with step $tF_{i-1}/F_i$. This grid has mesh $\gcd(t,F_i)/F_i$, with each point repeated $\gcd(t,F_i)$ times. For every circle interval the count minus $F_i$ times the length has absolute value $O(t)$: only points near the two endpoints can change membership under the perturbation. By integration against a function of bounded variation, its block sum differs from $F_i$ times its circle integral by at most $O(t)$ times its total variation.

For $v=c$ or $c/31$, extend $f_v$ to the circle by linear interpolation on the $v$-grid; this has total variation $O(\ln(2c))$ since the samples off zero increase and then decrease. Its circle integral equals its exact grid mean by the trapezoid rule for linear functions. Take $t=1$ with $v=c$ and $t=31$ with $v=c/31$. After removing complete periods, greedily break the requested prefix into Fibonacci blocks. There are $O(\ln(2c))$ blocks, since after using $F_i$ the remainder is below $F_{i-1}$ whenever the original remainder was below $F_{i+1}$. It follows that both centered prefix errors are $O((\ln(2c))^2)$. This is the uniform bound used in (1), now at the stated explicit numerator. It applies also to all representative products.
