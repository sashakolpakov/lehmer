# Recovering the subset count from the constant character

A small error in the [binomial test](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) allows a larger than expected support only if the long-time limit of the match fraction is itself large. We give a quantitative comparison in both directions. This also shows what is gained by taking the test almost up to the prime, in place of a length chosen before the prime.

## The estimate

Let $p$ be an odd prime of bit length $n$, let $y$ have order at least $n$, and put $N=n+1$. Write $S=\ln|B_N(y)|$ for the log number of distinct subset sums on $N$ powers starting with one, $R_j=N_j(0)/4^j$ for the probability of a binary difference return, and $F=-\ln R_N$. The log count on $n$ powers differs from $S$ by at most $\ln2$. Use the [match fractions and targets](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) and let

~~~math
       b=\frac{\sum_a L(a)}{p L(0)}=\lim_{j\to\infty}J(j),
       \qquad A=1+\sum_{j=1}^{2k^3}(T_k(j)-J(j))_+ .
~~~

**Theorem.** Suppose $k\to\infty$, $N\ge k$ and $A=o(k)$. Then $h=S/N\to0$. With $z=\min(\ln(1/h),\ln(k/A))$ we have

~~~math
 \boxed{\begin{aligned}
    0&\le F-\ln(pb)\ll N/k+F/z,
    \\ S&\ll N/k+\ln(pb).
 \end{aligned}}                                                       \tag{1}
~~~

If in addition the sum of absolute discrepancies is $o(k)$ through $2k^3$, either for $J$ or for $J-b$, then

~~~math
              \boxed{\displaystyle S\asymp N/k+\ln(pb).}            \tag{2}
~~~

All constants are absolute. In particular, on any sequence of small shortfalls with $kS/N\to\infty$, the constant character alone recovers the leading log cost, $\ln(pb)\sim-\ln R_N$.

### A direct finite comparison

At any $N\ge8$ set $m=\lfloor N/4\rfloor$. Then

~~~math
             -2\ln R_m-F-\ln 4\ \le\ \ln(pb)\ \le F.                 \tag{3}
~~~

At the cut with $s$ preceding positions define

~~~math
      a_s(x)=N_s(y^{-1}x)/4^s,\qquad
      c_s(x)=N_{N-1-s}(-y^{N-1-s}x)/4^{N-1-s},\qquad
      Z_s=\sum_x a_s(x)c_s(x).
~~~

Thus the [cut counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) satisfy $F_s/4^{N-1}=a_s c_s$. The two factors are probability masses. Since omitting a digit fixes it to zero and the probability of this event under a return lies between one half and one, $R_N\le Z_s\le 2R_N$ by the [one-bit calculation](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#a-square-of-four-weights). With $\mu_s=a_s c_s/Z_s$,

~~~math
        pb=\frac{\sum_s Z_s V_s}{\sum_s Z_s},
        \qquad V_s=\sum_{x,x'}\min(\mu_s(x),\mu_s(x')).
~~~

The upper bound is

~~~math
         V_s\le\left(\sum_x\sqrt{\mu_s(x)}\right)^2
                   \le 1/Z_s\le 1/R_N
~~~

by Cauchy–Schwarz. For the lower bound $\min(a,b)\ge ab/\max_x\mu_s(x)$ when $a,b$ are values of $\mu_s$. Also each unconditioned difference law has its maximum at zero by autocorrelation, and $R_j$ decreases with $j$ by convolution. Hence whenever $m\le s\le N-1-m$,

~~~math
        V_s\ge1/\max_x\mu_s(x)\ge Z_s/(R_sR_{N-1-s})
                                         \ge R_N/R_m^2 .
~~~

At least half the cuts satisfy the condition, contributing at least one quarter of the total weight. This proves (3). In particular $0\le F-\ln(pb)\le2\ln(R_m/R_N)+\ln4$.

### Using the shortfalls

The [multiscale entropy bound (1)](entropy-on-many-scales-from-the-shortfalls-against-pascals-triangle.md#theorem) at $\delta=1/4$ gives $h\to0$ and

~~~math
                   \ln(R_m/R_N)\ll N/k+S/z.
~~~

We have $F\le S\le96 F$ by the [largest atom comparison](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality). Substitution into (3) proves the first line of (1) since $N/k\ge1$. Now $z\to\infty$, so the term with $F/z$ can be absorbed. This proves the second line.

For the reverse estimate in (2), $S\ge F\ge\ln(pb)$ is already known. We also have $1-J(k)\gg1$. Indeed the [comparison with the normal tails](an-integer-test-against-one-row-of-pascals-triangle.md#from-the-binomial-row-to-the-normal-tail) and monotonicity bound $J(k)$ away from one by averaging on $[k/2,k]$. In the centered case they first give this for $J(k)-b$, and $b\le e^S/p=o(1)$ since $S=o(N)$. The [loss estimate](a-square-root-bound-for-the-loss-of-all-matches.md#statement) gives $1-J(k)\ll\sqrt k D\ll\sqrt{k S/N}$, using $D^2\ll S/N$ by the single-digit comparison. This proves the missing lower bound.

## Testing uncentered matches near the prime

Suppose $M>2k^3$ and $\sum_{j=1}^M|J(j)-T_k(j)|\le C_k$ with $C_k=o(k)$. Then

~~~math
         S\ll N/k+\ln\left(\frac{p C_k}{M-2k^3}\right)               \tag{4}
~~~

because $J(j)\ge b$ and $T_k(j)=0$ past $2k^3$. For example, when $n\ge k^2$ and $M=\lfloor p^{1-1/k}\rfloor$, (2) and (4) imply

~~~math
                         \ln|B_n(y)|\asymp n/k .
~~~

This assertion applies to **any** multiplier passing that long comparison, with no lifting hypothesis. Under failure of growth the [simultaneous roots theorem](a-positive-proportion-of-root-degrees-in-the-same-prime-field.md#finite-statement) at $\varepsilon=1/k$ supplies such examples on a positive proportion of primes in every sufficiently large bit length for each fixed large $k$.

At the other end, the [lower bound from distinct sums](a-large-constant-character-forced-by-agreement-with-the-binomial-tails.md#a-restriction-on-the-first-powers-and-the-entire-tail) bounds $\ln(pb)$ below when $A$ is bounded and $n$ is large enough. Together these estimates constrain the length before the constant term dominates. They leave open the exclusion of bounded discrepancy.
