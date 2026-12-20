# One Abel derivative of the Cayley distance polynomial

The graph here uses the first $n$ powers as generators. Both signs and arbitrary repetitions are allowed. Count each vertex once, at its shortest distance. The remaining uniform question can be phrased entirely as a comparison between the value and derivative of one finite polynomial at $1/2$.

## The graph question

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. Form the undirected Cayley graph of the **additive** group $\mathbb F_p$ on the steps $\pm x^i$ for $0\le i<n$. Put

~~~math
 \begin{aligned}
    d(v)&=\mathop{\mathrm{dist}}(0,v),\qquad V_k=|\{v:d(v)\le k\}|,
    \\ Z(z)&=\sum_{v\in\mathbb F_p} z^{d(v)}
          =(1-z)\sum_{k\ge0}V_k z^k \quad(0\lt z<1).
 \end{aligned}
~~~

**Open inequality.** Is there an absolute $c>0$ such that for every such graph

~~~math
   \boxed{\displaystyle
        \frac{Z'(1/2)}{2Z(1/2)}\ \ge\ c\ln Z(1/2)\ ?}                 \tag{1}
~~~

The left side is the mean distance when a vertex is sampled with probability proportional to $2^{-d(v)}$. The right side uses just the probability of the origin under that same law. There is an equivalent two-value question, with a possibly different absolute constant,

~~~math
     \boxed{\displaystyle Z(1/4)\le Z(1/2)^{1-c}.}                    \tag{2}
~~~

**Theorem.** Each of (1) and (2) is equivalent to uniform exponential growth of ordinary binary sums on the first $n$ powers at every eligible prime and multiplier. The choice $1/2$ can be replaced by any fixed $z\in(0,1)$, using $zZ'(z)/Z(z)$ and the two values $z,z^2$ respectively. The constants may depend on $z$.

Equivalently, if $\mu(v)=2^{-d(v)}/Z(1/2)$, then (1) asks whether Shannon entropy is at least $1+c\ln2$ times min-entropy. In (2) collision entropy must be at least $1+c$ times min-entropy. These follow by writing out the three entropies.

## The Abelian and Tauberian directions

Use $F(t)=\ln Z(e^{-t})$ for $t>0$. Then

~~~math
         -F'(t)=\mathbb E_t d,\qquad F''(t)=\mathop{\mathrm{Var}}_t d,
~~~

where the subscript indicates weights $e^{-td(v)}$. The Abelian step passes from ball counts to $F$ by the geometric average above. Convexity gives the one-sided estimates needed to recover the mean radius,

~~~math
     \frac{F(t)-F(t+a)}a\le -F'(t)
               \le \frac{F(t-a)-F(t)}a \qquad(0\lt a\lt t).                \tag{3}
~~~

The left inequality holds for every $a>0$. In particular (2) implies (1) directly. The converse below is a statement about the whole family of graphs.

### If ordinary growth is uniform

Suppose the binary log count is at least $\gamma n$ with $\gamma>0$. Every binary sum is reachable in at most $n$ steps, so $V_n\ge e^{\gamma n}$. Choose one shortest signed monomial for each vertex, breaking ties lexicographically on the exponents of the $2n$ signed labels. Every divisor of a chosen monomial is chosen by the same rule, since replacing a divisor by an earlier representative improves the whole monomial. This is the [shortest representative argument](../../research/lehmer-mahler-measure/cayley-balls-and-the-binary-subset-sum-growth-series.md#shortest-representatives-and-their-supports).

A shortest word uses at most one sign of each label. The number of monomials of degree at most $n$ on at most $\delta n$ distinct indices is at most

~~~math
             \sum_{j\le\delta n}\binom nj^2 2^j,
~~~

by choosing indices, signs and positive multiplicities of total at most $n$. For sufficiently small fixed $\delta>0$ this is less than $e^{\gamma n}$ for large $n$, by $\binom nj\le(en/j)^j$. Thus one selected word has at least $\delta n$ distinct indices. Its squarefree divisors are distinct chosen representatives. For every fixed $t>0$,

~~~math
     n\delta\ln(1+e^{-t})\le F(t)
           \le n\ln\frac{1+e^{-t}}{1-e^{-t}} .
~~~

The upper bound counts all signed integer coefficient vectors by their one-norm. Choose a fixed $T>2t$ so large that the upper bound at $T$ is at most half the lower bound at $t$. By convexity,

~~~math
         F(t)-F(2t)\ge\frac{t}{T-t}(F(t)-F(T))
                      \ge\frac{t}{2(T-t)}F(t).
~~~

This gives the two-value inequality and hence the derivative inequality. Finitely many smaller graphs can be absorbed since each has a nonzero distance.

### If ordinary growth fails

Use the [selected prime inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) with binary log count $M=o(n)$ tending to infinity. For any fixed $s>0$ the [fixed-size entropy bound](sparse-poisson-digits-carry-the-full-entropy.md#statement) on a uniform set of $\lfloor sM\rfloor$ positions implies

~~~math
               \ln V_{\lfloor sM\rfloor}\ge M-o(M).                 \tag{4}
~~~

For the other direction use the [lifting unit](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) with log measure $h$ and degree $d$, where $nh\sim M$ and $d\ln n=o(M)$. Every path of length at most $An$ is the reduction of an integer reading at this unit with sum of absolute coefficients at most $An$. Thus for fixed $A>0$ the [embedding count](sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives

~~~math
              \ln V_{\lfloor An\rfloor}
                   \le nh+d\ln(6(An+1))=M+o(M).                     \tag{5}
~~~

Only the existence of the reduction is needed for this upper bound. Extra equalities modulo the prime can only decrease the count.

Fix $t>0$. For $A>(\ln2)/t$ the contribution to $Z(e^{-t})$ from distances larger than $An$ is at most $p e^{-tAn}=o(1)$. The upper bound (5) and the lower bound $Z(e^{-t})\ge e^{-tsM}V_{\lfloor sM\rfloor}$, followed by $s\downarrow0$, show that

~~~math
               F(t)=M+o(M)\qquad(t>0\text{ fixed}).                  \tag{6}
~~~

Equation (3) now gives $-F'(t)=o(M)$ at every such $t$. Hence on the very same graphs both ratios $-F'(t)/F(t)$ and $(F(t)-F(2t))/F(t)$ tend to zero. This proves the theorem.

There is also a converse from (6) to the individual ball estimate. With $u=\lfloor sM\rfloor$ split the series at $u$ to obtain

~~~math
             Z(e^{-t})\le V_u+e^{-tu/2}Z(e^{-t/2}).
~~~

The second term is exponentially smaller than the left side by (6). Together with (5) this proves $\ln V_u=M+o(M)$ for every fixed $s>0$. Only positivity and the exponential change of weight enter this Tauberian step.

## An unconditional estimate at every prime

Put $t=\ln2$, $A=F(t)=\ln Z(1/2)$ and $u=\ln(n/A)$. Then $u>0$ since $A\le\ln p\le n\ln2$. For every graph in the question we have

~~~math
 \boxed{\displaystyle
     \frac{Z'(1/2)}{2Z(1/2)}
       \ \ge\ \frac{\ln Z(1/2)-\ln Z(1/4)}{\ln2}
       \ \ge\ \frac{A}{u+\ln(1+u)+3}.}                              \tag{7}
~~~

Indeed take $T=t+u+\ln(1+u)+\ln4>2t$. Counting integer vectors as above and using $e^{-T}\le1/8$ gives

~~~math
       F(T)\le 3n e^{-T}=\frac{3A}{8(1+u)} .
~~~

The middle quotient in (7) is at least $(A-F(T))/(T-t)$ by convexity. Finally

~~~math
   \frac{u+\ln(1+u)+\ln4}{1-3/(8(1+u))}
          \le u+\ln(1+u)+3,
~~~

since dividing by the denominator adds at most $3(2u+\ln4)/(5(1+u))\le6/5$. This proves (7). Along any selected sequence with vanishing rate, (6) gives $u=\ln(n/M)+o(1)$. Thus the unresolved loss in this universal estimate is logarithmic in the inverse rate.

## Locating the distance with a dominant conjugate

Suppose the selected lifting unit has a conjugate whose absolute log modulus is the whole log measure $h$. Set

~~~math
            M_0=nh,\qquad L=\ln(1/h),\qquad K=M_0/L .
~~~

The [estimates (5) at the selected widths](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) give $K\to\infty$, $M-M_0=o(K)$ and $d\ln n=o(K)$. Indeed for $n=2^j$, the excess is $O(M/j)$, $L=O(\ln j)$, and $d\ln n\ll M h^{1/3}/L$.

**Sharper conclusion.** For every fixed $t>0$,

~~~math
     \boxed{\displaystyle
           F(t)=M_0-tK+o(K),\qquad -F'(t)=K+o(K).}                   \tag{8}
~~~

In fact $d(v)/K\to1$ in probability with exponentially small tails on scale $K$ under the weights $e^{-td(v)}$.

For the lower bound take $a=1/L$, $b=\lfloor a/(2h)\rfloor$ and $w=\lceil(\ln b+2a)/h\rceil$. Use $J=1+\lfloor(n-2b)/w\rfloor$ windows starting at $0,w,2w,\ldots$ with the first $2b$ sites fitting in the word. The conjugate is real, as a nonreal conjugate would have a partner on the same side of the circle. Reverse exponents if necessary. The [even-offset construction](sparse-digits-at-the-logarithmic-scale-for-a-dominant-conjugate.md#two-independent-lists-with-small-loss) gives $b^J$ distinct sums of $J$ terms. Indeed the proof there needs just $1/b=o(a)$ for the separation. The exact binary lift preserves all these sums. Here

~~~math
         J\sim K,\qquad
         J\ln b\ge M_0-2bh-J(2a+h)=M_0-o(K)
~~~

since $\ln b\sim L$. This gives $F(t)\ge M_0-tK-o(K)$.

Conversely, for any fixed $0<\epsilon<1$, take $k=\lfloor(1-\epsilon)K\rfloor$. Counting nonnegative multiplicities of the $2n$ signed labels gives

~~~math
   \ln V_k\le\ln\binom{2n+k}k
        \le k\big(L+\ln L+O_\epsilon(1)\big)\le(1-\epsilon/2)M_0
~~~

eventually. Between $k$ and $An$ the terms at distances greater than $k$ have total at most $\exp(M_0+o(K)-tk)$ by (5) with its sharper error. The remaining tail beyond $An$ is negligible as before. Sending $\epsilon\downarrow0$ proves the first formula in (8), and (3) gives the second. For either tail at relative distance $\epsilon$ from $K$, use the ratio of the series at $t$ and $t\pm t/2$ in the exponential Markov bound. Each probability is at most $\exp(-t\epsilon K/2+o(K))$.

In particular, on such a subsequence all three quantities in (7) are asymptotic to $K$. The theorem gives a single finite graph inequality equivalent to the desired growth bound. Establishing (1) or (2) uniformly remains open.
