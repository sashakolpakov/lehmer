# Counting signable sets between the first two moment thresholds

Let $\beta$ be a nontorsion algebraic unit with degree $d$ and log Mahler measure $H\to0$. Take $n$ consecutive powers starting at one, with $M=nH$ and $d\ln(6n)=o(M)$. Let $K$ be a uniform set of $k$ positions, $k$ even. Write $T(K)$ for the number of signings on **all** its sites with both $\sum_{i\in K}\sigma_i\beta^i=0$ and $\sum_{i\in K}\sigma_i=0$. Put $w(K)=2^{-k}T(K)$ and $U_k^0=\Pr(T(K)>0)$.

## Statement

**Theorem.** For each fixed $1<\lambda<2$ and $k/M\to\lambda$,

~~~math
 \boxed{\displaystyle
        -\frac{\ln U_k^0}{M}\ \longrightarrow\ (1-\lambda\ln2)_+.}    \tag{1}
~~~

Indeed under the law of a uniform successful signing, with its set drawn proportionally to $T(K)$, one has

~~~math
        \frac{\ln T(K)}M\ \longrightarrow\ (\lambda\ln2-1)_+
             \qquad\text{in mean absolute deviation}.                \tag{2}
~~~

The proof also works when $\lambda\ge2$ is fixed. The conditional law of the signing given the support is uniform among the $T(K)$ choices. The key quantity in (2) is its entropy, which one can bound by studying a short random list of signs with a second valid signing on the same positions. The [unrestricted moment theorem](fractional-moments-of-balanced-signings-on-a-random-set.md#the-signing-law) already gives the first and second moments used below, without restrictions on the roots.

## The entropy of a short sample with two colours

Use a uniformly random successful signing on $k$ distinct positions in uniformly random order. Write $Y_j$ for its signed position in slot $j$, taking $2n$ possible values. By the first moment theorem,

~~~math
          \mathsf H(Y_1,\ldots,Y_k)=k\ln(2n)-M+o(M).                 \tag{3}
~~~

Indeed the loss from forbidding repetitions among the positions is $O(k^2/n)=o(M)$. We also need the fact that, for any fixed $0<u<\lambda-1$ and $j=\lfloor uM\rfloor$,

~~~math
         \mathsf H(Y_1,\ldots,Y_j)=j\ln(2n)-o(M).                    \tag{4}
~~~

To prove this, prescribe the first $j$ signed positions. The remaining $b=k-j$ positions must meet one target. Ignore balance and write $a=b/M>1$ eventually. The sum, over all $b$-sets on the remaining sites, of their fair sign probabilities of this target, times $(aH)^b$, is at most

~~~math
       \int\prod_i(1+aH\Re\chi(\beta^i))\,d\chi
                            \le \exp((a-1)M+o(M)),
~~~

using the product on the remaining sites. In fact the target coefficient of the product is bounded by the integral since all factors are nonnegative, and all sizes contribute nonnegative coefficients. Reinserting the omitted factors can only increase the integral by Fourier positivity. Bound by the exponential and apply the [full pressure estimate (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). As $\ln(\binom{n-j}b(aH)^b)=b+o(M)$, the conditional probability of completion under unrestricted sampling without replacement is at most $e^{-M+o(M)}$. The total success probability is $e^{-M+o(M)}$ by the first moment. This bounds the likelihood ratio of each prefix by $e^{o(M)}$ and proves (4).

Draw a second signing independently given the same set, and mark each slot with colour $1$ where the signs agree and $2$ where they differ. Let $Z_j=(Y_j,C_j)$ include this colour. Adding and subtracting the two equations shows that each colour separately reads zero. We have exchangeability of the sequence of $Z_j$ and

~~~math
    \mathsf H(Z_1,\ldots,Z_k)=
       k\ln(2n)-M+\mathbb E_{\rm ret}\ln T(K)+o(M).                    \tag{5}
~~~

Here $\mathbb E_{\rm ret}$ is expectation under the successful signing law.

Fix small positive numbers $\kappa,\theta_0$. We can choose $r,t$ proportional to $M$ with $(r+t)/M\le\theta_0<\lambda-1$ and $r/t\le\kappa$, with the following properties. Write $A=(Z_1,\ldots,Z_r)$, $B=(Z_{r+1},\ldots,Z_{r+t})$, and $P_A$ for the conditional law of $Z_{r+1}$ given $A$. Let $P_A^Y$ be its signed position marginal. In nats,

~~~math
 \begin{aligned}
    \mathbb E D(\mathcal L(B\mid A)\Vert P_A^{\otimes t})&\le\kappa t,
   \\ \mathbb E D(P_A^Y\Vert\mathrm{Unif}(2n))&\le 2\kappa+o(1).
 \end{aligned}                                                        \tag{6}
~~~

To see this, set $b_i=\mathsf H(Z_{i+1}\mid Z_1,\ldots,Z_i)$. These numbers decrease by exchangeability and conditioning. They stay within a bounded distance of $\ln(4n)$ for $i\le\theta_0 M$ by (5), since each deficit is nonnegative and the total deficit is $O(M)$. Use finitely many adjacent intervals $[r,r+t]$ at geometrically increasing scales, each with $t/r\ge1/\kappa$, ending below $\theta_0 M$. Take enough intervals that one has $b_r-b_{r+t}\le\kappa$. The smallest endpoint is still a fixed positive fraction of $M$ up to rounding. The first line of (6) follows from the chain rule, using that each slot of $B$ has marginal $P_A$ given $A$. For the second, (4) on a slightly longer prefix shows that the signed positions in $B$ given the preceding signed positions have entropy at least $t\ln(2n)-o(M)$. Further revealing the first $r$ colours costs at most $r\ln2$. Use subadditivity given $A$.

For some small fixed $a>0$ form sets of ordinary positions

~~~math
       I_c=I_c(A)=\{i:P_A(\text{position }i,\ C=c)\ge a/n\},
                    \quad c=1,2,\qquad u_A=|I_1\cap I_2|/n.
~~~

The index marginal is within $O(\sqrt\kappa)+o(1)$ of uniform in expected total variation by (6). Hence the expected fraction outside both sets is $O(a+\sqrt\kappa)+o(1)$. On their intersection a colour costs at most $\ln2$ and elsewhere predicting the more likely colour at each site has total error mass at most $a$. The binary entropy bound for that prediction, or concavity on the complement, gives

~~~math
    b_r\le\ln(2n)+(\mathbb E u_A)\ln2+
                                O(\sqrt\kappa+a\ln(1/a))+o(1).        \tag{7}
~~~

Let $S(B)$ be the two sums of the signed powers in $B$, one in each colour. The [independent probe argument (3)](transferring-independent-probes-to-two-coloured-signings.md#the-block-and-its-labels) proves that for every $\epsilon>0$ we can first choose $a$ small, then $\theta_0$ small and $\kappa$ small enough, so that

~~~math
               \mathsf H(S(B)\mid A)
                   \ge H\,\mathbb E(|I_1|+|I_2|)-\epsilon M.          \tag{8}
~~~

Since the full sums in both colours vanish, $S(B)$ is determined by $A$ and the remaining suffix. Thus the mutual information between $B$ and the suffix given $A$ is at least the left side of (8). Subadditivity within the two groups given $A$ gives

~~~math
      \mathsf H(Z_1,\ldots,Z_k)
           \le r\ln(4n)+(k-r)b_r-\mathsf H(S(B)\mid A).
~~~

By (5), (7), (8) and the union size bound,

~~~math
       \mathbb E_{\rm ret}\ln T(K)
          \le (k\ln2-M)\mathbb E u_A+O_\lambda(\epsilon M)+o(M),
~~~

taking $a,\theta_0,\kappa$ sufficiently small. Letting $\epsilon$ decrease gives the upper bound by $(\lambda\ln2-1)_+$ after division by $M$.

To finish, $\mathbb E_k T(K)=\exp((\lambda\ln2-1)M+o(M))$ by the first moment. By size weighting, $\Pr_{\rm ret}(T(K)\le e^{-vM}\mathbb E_k T(K))\le e^{-vM}$ for every $v>0$. Together with $1\le T(K)\le2^k$ under that law this gives (2). Also $U_k^0\le\min(1,\mathbb E_k T(K))$ and

~~~math
       U_k^0=\mathbb E_k T(K)\,\mathbb E_{\rm ret}(1/T(K))
                \ge\mathbb E_k T(K)\exp(-\mathbb E_{\rm ret}\ln T(K)).
~~~

This proves (1) using (8). The same reasoning determines $\ln\mathbb E_k w(K)^s/M$ for $0<s\le1$, by interpolation above between the indicator and the first moment, and Jensen below under the successful signing law. Its limit is $-s-(1-s)(1-\lambda\ln2)_+$.
