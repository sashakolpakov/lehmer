# The cost of adding random powers to an arbitrary set

## A smaller sample and an arbitrary starting set

In a prime cycle let $`y_0,\ldots,y_{n-1}`$ be a list. Write $A(I)$ for the set of binary sums on positions $I$. Fix **any** nonempty $B$ in the cycle before drawing a uniform $l$-subset $O$ of the positions. Consider the extra log support

~~~math
                  D_B(O)=\ln|B+A(O)|-\ln|B|.
~~~

For positive parameters $h$ and $C$ suppose

~~~math
       h\to0,\qquad R=\ln(nh/l)\to\infty,\qquad
       R=o(l),\qquad h R\to0,\qquad \ln|B|\le C l .
~~~

Fix $C>0$ and $`0<\eta<1`$. Let $\mathcal H(\eta)=-\eta\ln\eta-(1-\eta)\ln(1-\eta)$. Under the pressure conditions below,

~~~math
 \boxed{\displaystyle
 \frac1l\ln\Pr\{D_B(O)\le(1-\eta)l\ln2\}
       \le-\eta R+\mathcal H(\eta)+\eta\ln C+o(1).}                   \tag{1}
~~~

The estimate is uniform over $B$. With the segment bounds below the maximum over $B$ attains equality up to $o(1)$. It suffices for this lower construction to use the binary sumset of a segment for $B$. The sample can meet the segment.

For uniform exponential growth it would suffice to beat (1) with **one** choice of $B$ by any fixed positive amount on the scale shown. At the [common sample size](a-lower-bound-for-random-deletions-from-two-binary-counts.md#a-common-sample-size-for-almost-every-stride) $b$ this applies with $l=\lfloor b/\ln(nh/b)\rfloor=o(b)$. There is no requirement that the elements of $B$ be powers or sums of powers.

## Conditions and an estimate for real moments

Use normalized Haar probability $\mu$ on characters, write $`c_i(\chi)=\Re\chi(y_i)`$ and $`w_i=(1+c_i)/2`$. Require the [two estimates (2)](a-relative-error-for-growing-collision-moments-on-one-set.md#two-estimates-for-one-character) at $h$. Namely

~~~math
 \ln\mathbb E_\mu e^{t\sum_{i\in J} c_i}\le C_0 (t^2/h)|J|
         \qquad(0\lt t\le h)
~~~

with an absolute $`C_0`$, and at $t=h$ require the stronger bound $`o(h|J|)`$, including after every fixed positive harmonic, uniformly in $J$. Averages over subsets extend the quadratic estimate to weights in $[0,1]$ with $`|J|`$ replaced by their sum, by convexity of the log integral.

Let $\nu$ be the uniform probability on $B$ and $`g=|B||\widehat\nu|^2`$. By Parseval $g$ is a probability density against $\mu$, bounded by $`|B|`$. Put

~~~math
                 F(I)=\int g\prod_{i\in I} w_i\,d\mu .
~~~

This is $`|B|`$ times the collision probability for a uniform element of $B$ plus an independent fair binary sum on $I$. Thus $`1\ge F(I)\ge e^{-D_B(I)}`$. In particular the upper bound below on $`\Pr\{F(O)\ge 2^{-(1-\eta)l}\}`$ implies (1). It covers increments measured by Shannon entropy as well since the Shannon entropy of the sum is at least its negative log collision probability.

Let $k$ be real with $k\ln2=R+O(1)$, and put $z=a h$ for a fixed $a>0$. We show

~~~math
 \boxed{\displaystyle
       \ln\sum_{I\subseteq[0,n)} z^{|I|} F(I)^k
             \le n z2^{-k}+\frac{z}{h}\ln|B|+o(l).}                   \tag{2}
~~~

### Integer part of the moment

Let $m=\lfloor k\rfloor$, $\theta=k-m$ and $`Y_i=\prod_{j=1}^m w_i(\chi_j)`$. The estimates on [large products (6)](a-relative-error-for-growing-collision-moments-on-one-set.md#sites-with-large-product) and [small products](a-relative-error-for-growing-collision-moments-on-one-set.md#sites-with-small-product) have the following joint consequence. For any fixed $`0<\epsilon<1`$ there is $`c_\epsilon>0`$ such that with $`\delta=e^{-c_\epsilon m}`$ and **any** joint law of the $m$ characters with relative entropy $K$ against $\mu^m$,

~~~math
 \begin{aligned}
 \mathbb E\#\{i:Y_i\ge\delta\}
       &\le n e^{-3m}+(1+\epsilon)K/(mh),
 \\ \mathbb E\sum_i\min(Y_i,\delta)
       &\le (1+o(1)) n 2^{-m}+\epsilon K/(mh).
 \end{aligned} \tag{3}
~~~

Indeed take the small constant in those proofs sufficiently small in terms of $\epsilon$, with the auxiliary parameter $1+z$ in the small-product proof set to one. The same $\delta$ works for both estimates.

### The fractional part with the initial density

Use the [real moment argument](real-collision-moments-and-partial-binary-loss.md) with the extra density $g$. Conditional on the $m$ characters, separate the positions with $`Y_i\ge\delta`$ from the other positions $V$. Since $F$ decreases on adding sites, their total contribution to the sum over $I$ of $`\prod_{i\in I}(zY_i) F(I)^\theta`$ costs at most the factor $`\prod_{i\notin V}(1+zY_i)`$, leaving the corresponding sum over subsets of $V$. Write

~~~math
       q_i=\frac{z2^{-\theta}Y_i}{1+z2^{-\theta}Y_i}\qquad(i\in V).
~~~

The remaining sum is $`\prod_{i\in V}(1+z2^{-\theta}Y_i)`$ times the expectation of $`(2^{|U|}F(U))^\theta`$ on an independent sample $U$ of $V$ with probabilities $`q_i`$. By Jensen that expectation is at most

~~~math
     \left(\int g\prod_{i\in V}(1+q_i c_i)\,d\mu\right)^\theta .
~~~

The log of this factor is at most $`O_a(\sqrt\delta)(\ln|B|+\sum_{i\in V}q_i)`$. Indeed use Hölder with exponent $v=\delta^{-1/2}$ on the product. The other norm is at most $`|B|^{1/v}`$. For the product use $`1+q_i c_i\le e^{q_i c_i}`$ and the weighted quadratic estimate at $`t=v\max q_i\le a h\sqrt\delta`$, omitting this step if all $`q_i`$ vanish. Dividing the resulting log bound by $v$ gives at most $`C_0(t/h)\sum q_i`$.

Consequently the log of the conditional sum is at most

~~~math
       z\#\{i:Y_i\ge\delta\}
            +(1+O_a(\sqrt\delta))z2^{-\theta}\sum_i\min(Y_i,\delta)
            +O_a(\sqrt\delta)\ln|B| .                                \tag{4}
~~~

Integrating the conditional sum against $`(g\,d\mu)^m`$ gives the sum in (2). Tilt this product law by the conditional sum, normalized to be a probability. Write $K'$ for the relative entropy against the product law. Its relative entropy $K$ against $\mu^m$ is at most $`K'+m\ln|B|`$ by the density bound. The log of the integral is the tilted expectation of the conditional log sum minus $K'$. By (3)–(4) it is at most

~~~math
     (1+o(1)) n z 2^{-k}
       +(1+3\epsilon)\frac{z}{mh}(K'+m\ln|B|)-K'+o(l).
~~~

Here $`n z2^{-k}=O_a(l)`$ with the offset in $k\ln 2$ fixed, and $n z e^{-3m}=o(l)$. The coefficient of $K'$ is negative for large $m$ since $z/h=a$. First take the asymptotic upper bound and then let $\epsilon\downarrow0$. This proves (2).

## The threshold and attainment

Put $k\ln2=R+c$ in (2) for a fixed real $c$. Each contributing $l$-set counted in (1) supplies at least $z^l\exp(-(1-\eta)kl\ln2)$ to (2). Subtract $\ln\binom nl=l(1+\ln(n/l)+o(1))$ to get

~~~math
 \begin{aligned}
   \frac1l\ln\Pr\{D_B(O)\le(1-\eta)l\ln2\}
       &\le -\eta R + a(C+e^{-c})-1-\ln a+(1-\eta)c+o(1).
 \end{aligned}
~~~

Take $a=\eta/C$ and $e^{-c}=C(1-\eta)/\eta$. This proves (1).

Suppose there is a segment of length $u\sim Cl/h$ with log binary support at most $Cl$. Take $B$ to be the sumset of this entire segment. We also need a bound on doubling. Assume that

~~~math
       \ln |B+B|-\ln |B|=o(l/R).                                     \tag{5}
~~~

Choose an integer $j\ge\eta l$ with $j-\eta l=o(l/R)$ and $`(j-\eta l)\ln2\ge\ln |B+B|-\ln |B|`$, possible by $R=o(l)$. If exactly $j$ sites of $O$ fall inside this segment then $B+A(O)$ is covered by at most $2^{l-j}$ translates of $B+B$, proving the desired bound on $`D_B(O)`$. As $u/l\to\infty$ and $u/n\sim C e^{-R}$, Stirling's formula gives

~~~math
     \frac1l\ln\frac{\binom uj\binom{n-u}{l-j}}{\binom nl}
          =-\eta R+\mathcal H(\eta)+\eta\ln C+o(1).
~~~

## At the retained powers

Use the [retained minimizing inputs and strides](a-lower-bound-for-random-deletions-from-two-binary-counts.md#a-common-sample-size-for-almost-every-stride) under failure of uniform growth. Take $`y_i=x^{ri}`$ at the original prime and $`h=n^{-1}\ln|A([0,n))|`$. Let $b$ be the common sample size in that note and put

~~~math
        L=\ln(nh/b),\qquad l=\lfloor b/L\rfloor,\qquad
        R=\ln(nh/l)=L+\ln L+o(1).
~~~

The [lift bounds](the-number-of-small-binary-sumsets-below-the-growth-scale.md#lists-covered-by-the-formula) give $H\sim h$ and $f\ln(4n)=o(l/R)$ for its log measure and degree. Indeed $L\asymp T$, $h\le2\sqrt s$ and $f\ln(4n)\ll n s^{13/12}$ whereas $`b\sim n\sqrt s\,e^{-T}`$. The required limits follow since $T=o(\ln(1/s))$ and $ns\ge\ln 2$.

The pressure hypotheses hold on the prime cycle itself. For $`0<t\le h`$ sufficiently small, $`\exp(t c_i)`$ is at most $`(1+t c_i)\exp(O(t^2))`$. The integral of the product of the linear factors is determined by signed binary returns on the chosen sites. Binary equality lifts, so this integral agrees with the one at the unit. There use $`1+t c_i\le e^{t c_i}`$ and [both pressure estimates](a-relative-error-for-growing-collision-moments-on-one-set.md#two-estimates-for-one-character). For $`H<t\le h`$ increasing the coupling from $H$ costs at most $`(h-H)|J|=o(h|J|)`$ in the log integral on any mask $J$. Each fixed harmonic permutes prime characters eventually. This proves the uniform estimates and allows $B$ to be completely arbitrary in the prime cycle.

For attainment choose

~~~math
                    u=\left\lfloor\frac{Cl-f\ln(20n)}{H}\right\rfloor
~~~

and take the first $u$ positions. Then $u\sim Cl/h$. At the lift $\beta$ the embedding box gives $`\ln|B+B|\le uH+f\ln(20n)`$, also after reduction. Indeed the readings have digits at most two. Center a translate of the fundamental parallelepiped of the first $f$ powers at each reading in the embedding lattice of $\mathbb Z[\beta]$. In the full list of real and complex embeddings each coordinate has absolute value at most $`(2u+f)\max(1,|\sigma\beta|)^u`$ since $f\le u$ eventually. In real orthonormal coordinates, keeping both members of complex pairs in the norm, the lattice covolume is the square root of the absolute discriminant of the order, hence at least one. The box volume gives the asserted bound. In particular $`\ln|B|\le Cl`$. Conversely $`\ln|B|\ge uH`$ by the [native support bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at the lift, since the log count per position tends to zero, its minimal polynomial divides the fitted gcd there, and the binary comparisons are preserved. Thus (5) holds.

## A sufficient inequality with one starting set

For instance fix $C=1$ and $\eta=1/2$. At $n=2^j$ take the minimum rate $s$ and the sample parameters above. As in the [earlier finite test (5)](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle), seek constants $\epsilon>0$ and sufficiently small $`s_0>0`$ such that on a set of dyadic indices $j$ with divergent sum of reciprocals, either $`s\ge s_0`$ or some minimizing pair and some retained stride with $L>0$ and $1\le l\le n$ admit a nonempty $`B\subseteq\mathbb F_p`$ satisfying

~~~math
 \boxed{\begin{gathered}
       \ln|B|\le l,\qquad
       \Pr_O\{|B+A(O)|\le |B|\,2^{l/2}\}
          \ \ge\ \left((2+\epsilon)\sqrt{\frac{l}{nh}}\right)^l .
 \end{gathered}}                                                      \tag{6}
~~~

This time the positive gain is needed on the scale $l=o(b)$, and any starting set satisfying the size bound may be used. Under failure, (1) rules out the gain on all sufficiently large retained indices, and $s\to0$ there. Their complement has finite reciprocal sum, so (6) with the stated alternative implies uniform growth. Under uniform growth the alternative holds with $`s_0`$ small enough. The interval construction above reaches $2-o(1)$ in place of $2+\epsilon$. Establishing the fixed positive gain remains open.

In fact (6) can allow the choice of **any integer** $l$ in the range

~~~math
         \left\lceil n s^{13/12}\ln^2(1/s)\right\rceil
              \le l\le \lfloor b/L\rfloor .
~~~

This permits a substantially smaller exponent on the right. On the retained inputs the lower endpoint is $o(b/L)$ and at least a constant times $f\ln(4n)\ln^2(1/s)$. Throughout this range $R=\ln(nh/l)\to\infty$ and $R=O(\ln(1/s))$. Thus $R=o(l)$, $hR=o(1)$ and $f\ln(4n)=o(l/R)$ uniformly. Both the upper bound and attainment above still apply.
