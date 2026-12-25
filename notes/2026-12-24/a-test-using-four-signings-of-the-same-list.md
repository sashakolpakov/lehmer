# A test using four signings of the same list

## A single probability in the prime cycle

Let $p$ be an odd prime of bit length $n$, let $x$ have multiplicative order at least $n$ modulo $p$, and take $m\ge2$ even. For an ordered list $I$ of $m$ positions in $[0,n)$, with repetitions allowed, define a subset of the sign cube,

~~~math
     A_I=\left\{\sigma\in\{-1,1\}^m:
          \sum_j \sigma_j=0,\quad\sum_j\sigma_j x^{i_j}=0\bmod p\right\}.
~~~

Use componentwise multiplication of signs. Write $`N_I=|A_I|`$ and

~~~math
     E_I=\#\{(a,b,c,d)\in A_I^4: abcd=\mathbf 1\},\qquad
     P_m=\frac{\sum_{I:N_I>0} E_I/N_I^2}{\sum_I N_I}.
~~~

Thus $`E_I`$ is the additive energy in the binary cube, written multiplicatively. Draw a uniform pair $(I,a)$ with $`a\in A_I`$, then take $b,c$ independently uniformly in $`A_I`$. The probability that $abc$ is also in $`A_I`$ is exactly $`P_m`$. The denominator is positive by pairing slots.

**Theorem.** With $`S=\ln|\sum_{i<n}\{0,x^i\}|`$, the following are equivalent.

1. There is an absolute $c>0$ such that $S\ge cn$ at all sufficiently large eligible inputs.
2. For every sequence of eligible inputs and even $m\to\infty$ with $m/n\to0$,

~~~math
                          -\ln P_m=o(m).                              \tag{1}
~~~

3. The same assertion as in item 2 holds if the last signing $abc$ is only required to have sum zero modulo $p$, with its sign balance unrestricted.

The [exact rate on individual lists](#the-probability-given-the-list) gives a test at a fixed numerical threshold. The following finite bound proves one direction. Let $d$ be the largest number of positions with all binary sums distinct and $\delta=d/n$. Let $L$ be the number of different powers among $x^0,\ldots,x^{n-1}$ up to sign. For $`0\le i<L`$ let $`b_i`$ count occurrences of $\pm x^i$, put $`V=\sum_{i<L}b_i^2`$ and $z=\sqrt{m/(2V)}$. There are absolute constants $`c_0,C>0`$ such that, with $\eta=1/128$, for $`z\le c_0\delta`$,

~~~math
    \boxed{\displaystyle
    -\ln P_m\le C\left(\ln(2m)+m\,\frac{z^\eta}{\delta^{1+\eta}}\right).} \tag{2}
~~~

The converse uses the [intersection threshold](the-threshold-for-intersections-of-zero-subrelation-sums.md#above-the-threshold). Under failure of uniform growth take retained minimizing inputs and $m=2\lfloor S\rfloor$. Then $m=o(n)$, $m\to\infty$ and even the probability in item 3 is at most $\exp(-c m)$ for some fixed $c>0$.

There is a complementary lower bound on ordinary sums at every input. For $m\le n$,

~~~math
              S\ge -\ln P_m-O(m^2/n+\ln(2m)).                         \tag{3}
~~~

Indeed $`E_I\ge N_I^4/2^m`$ by Cauchy–Schwarz on products, hence $`P_m\ge\sum_I N_I/(2n)^m`$ by Cauchy–Schwarz in $I$. This last probability is at least $\exp(-O(m^2/n+\ln(2m)))/\exp(S)$. Require the signs to balance and the positions within each half to be distinct, at the indicated cost by the central binomial coefficient and sampling without replacement. The independent halves then have the same sum law on at most $\exp(S)$ values. Apply Cauchy–Schwarz again.

## An estimate for integer coefficients

The powers up to sign have representatives $`y_i=x^i`$ for $`0\le i<L`$, with $n/2\le L\le n$ and $`b_i\in\{1,2\}`$. Indeed two distinct powers can be opposite only at a distance of half the order. The maximum number with distinct subset sums on the representatives is still $d$, by reflection of individual bits and impossibility of using opposite powers together.

For integer vectors $h\in\mathbb Z^L$ put $`|h|_1=\sum |h_i|`$. We first show, for $`0<u\le c_1\delta`$ and sufficiently small absolute $`c_1`$,

~~~math
           \ln\sum_{\sum h_i y_i=0\bmod p}u^{|h|_1}
                          \ll n u^{2+\eta}/\delta^{1+\eta}.           \tag{4}
~~~

We may assume $n$ sufficiently large and $p$ odd. Bounded small $n$ can be excluded in (2) by decreasing $`c_0`$. For a uniform additive character put $`\chi(y_i)=e^{\mathrm i\theta_i}`$. The sum in (4) is the mean of the product of $`1+2\sum_{k\ge1}u^k\cos(k\theta_i)`$. For one site, uniformly in the angle, the logarithm of this factor is at most

~~~math
       \ln(1+2u\cos\theta_i)+2u^2\cos(2\theta_i)+O(u^3).
~~~

Use Hölder with exponents $1+u$ and $(1+u)/u$. The first power of each linear factor satisfies

~~~math
       (1+2u\cos\theta_i)^{1+u}
             \le (1+2u(1+u)\cos\theta_i)\exp(O(u^3))
~~~

by Taylor expansion with second derivative $O(u)$. Thus the first log moment is $O(nu^3+n u^{2+\eta}/\delta^{1+\eta})$ by the [uniform power saving (1)](a-uniform-power-saving-for-sparse-signed-returns.md). Its hypotheses hold at the shortened length $L$ with rank fraction $d/L\ge\delta$ and no opposite powers. For the other moment the exponent on each cosine is $2u(1+u)$. Doubling preserves the uniform character law. The [translated rank estimate](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray) gives log moment $O(nu^2/\delta)$, multiplied by $u/(1+u)$ in Hölder. This proves (4).

## The contribution of pairs

For a list $I$, group its slots by representative $`y_i`$. Write $`x^{i_j}=\epsilon_j y_i`$ where $`\epsilon_j=\pm1`$, so a signing has adjusted signs $`\sigma_j\epsilon_j`$. Call a balanced returning signing paired if every occupied group consists of two slots with opposite adjusted signs. Let $`M=\sum_I N_I`$ and $`M_2`$ count the paired signed words.

On any given list, the product of three paired signings cancels on each pair in adjusted signs since $`\epsilon_j^3=\epsilon_j`$. To check ordinary balance as well, restrict to the paired balanced signings $`B_I\subseteq A_I`$. If the list has groups of size two only, the set of **all** adjusted pair cancellations, pulled back to the original signs, is a coset of a subgroup of size $2^{m/2}$. Each unequal pair of original positions in a group contributes $\pm2$ to ordinary balance and each equal pair contributes zero. Thus if $`B_I`$ is nonempty, at least a fraction $1/(m+1)$ of the coset is balanced, by the central binomial coefficient. Cauchy–Schwarz on products within the coset gives at least $`|B_I|^3/(m+1)`$ quadruples from $`B_I`$ with product one. The same lower bound is trivial for empty $`B_I`$. Jensen with weights $`N_I/M`$ gives

~~~math
                    P_m\ge\frac1{m+1}\left(\frac{M_2}{M}\right)^3.    \tag{5}
~~~

Write $r=m/2$. Ignoring ordinary balance, the number of paired words is $`m!\sum_{|J|=r}\prod_{i\in J} b_i^2`$. Indeed each group of two allows $`2b_i^2`$ ordered signed choices, canceling the factorial $2!$ for its slots. Given the adjusted signs and groups, at every group with $`b_i=2`$ the original signs are independent fair signs from the two possible lifts, while the other groups are balanced. At least a fraction $1/(m+1)$ balance overall. Taking $r$ independent draws with weights $`b_i^2/V`$, distinctness costs at most $O(r^2/n)$ in negative log probability since the maximum weight is $4/V$ and $`z\le c_0`$. Therefore

~~~math
      \ln(M_2/m!)\ge r\ln V-\ln r!-O(r^2/n+\ln(2m))
                   =-m\ln z+Vz^2-O(m z^2+\ln(2m)).                  \tag{6}
~~~

For an upper bound on $M$ allow arbitrary sign balance. A group of net adjusted sign $`h_i`$ has exponential generating function at $z$ equal to

~~~math
                \sum_{l\ge0}
                  \frac{(b_i z)^{2l+|h_i|}}{l!(l+|h_i|)!}
                       \le \exp(b_i^2 z^2)(2z)^{|h_i|}.
~~~

The factorials account for the two adjusted signs and the factors $`b_i`$ for choosing the original positions. Multiply over groups, require $`\sum h_i y_i=0`$ and bound the degree $m$ coefficient by evaluation times $z^{-m}$. By (4),

~~~math
        \ln(M/m!)\le -m\ln z+Vz^2+O(nz^{2+\eta}/\delta^{1+\eta}).     \tag{7}
~~~

The leading terms cancel in (6)–(7), giving (2) via (5). Under uniform exponential growth, $\delta$ stays bounded away from zero by the [binary Sauer bound](the-rank-from-the-roots-of-the-signable-set-polynomial.md#counting-each-support-once), $S\le d\ln(\mathrm e n/d)$. This proves (1) and completes the equivalence.

The unresolved estimate is a subexponential lower bound for this weighted average of normalized cube energies without assuming a lower bound on $\delta$. The proof shows that even an exponential loss for individual lists need not be ruled out.

## The probability given the list

The conditional energy fraction

~~~math
                        Q_I=E_I/N_I^3
~~~

gives a numerical test. Use the above position law $`\Pr(I)=N_I/M`$ throughout. For the following limits, the probability of a deviation of any fixed positive size is at most $\exp(-c m)$ for a suitable $c>0$ along the indicated sequence. Write $`L_0=\ln2`$.

**Under uniform growth**, on every sequence with $m\to\infty$, $m=o(n)$,

~~~math
                            Q_I^{1/m}\longrightarrow 1 .             \tag{8}
~~~

**Under failure**, at retained minima take $`m/S\to t>1/L_0`$ and put $a=1/t$. Then, up to errors tending to zero with the same exponential tail convention,

~~~math
     \boxed{\displaystyle
     -\frac1m\ln Q_I\longrightarrow\min\{a,\ln(4/3),L_0-a\}.}       \tag{9}
~~~

In particular $`Q_I^{1/m}\to 3/4`$ throughout $1/\ln(3/2)\le t\le 1/\ln(4/3)$, including both endpoints.

Thus for uniform growth it would suffice, for example, to prove that on every sparse sequence the probability of $`Q_I\ge(0.76)^m`$ stays bounded away from zero. By (8) any such fixed cutoff strictly between $3/4$ and one gives an equivalent test. It does not use $S$ to specify the experiment.

### Typical lists under uniform growth

For a signed word count the slots in groups other than cancelling pairs, in adjusted signs. Denote this number by $R$. Under uniform growth, $\delta$ is bounded below. Equations (6)–(7) also give

~~~math
                         \ln\mathbb E\,2^R=o(m).
~~~

Indeed mark each slot of such a group by a factor two in the generating function. At a group of net zero the degree two term is unchanged, so the new factor is at most $`\exp(b_i^2 z^2+O(z^4))`$. For nonzero net $`h_i`$ use the previous bound with $2z$ in place of $z$, absorbing $`\exp(3 b_i^2 z^2)`$ in an increased base $`(8z)^{|h_i|}`$. Thus the extra errors are $O(n z^4)$ and the use of $8z$ in (4), both giving $o(m)$ on these sequences. Dividing by (6) proves the claim.

For any small fixed $\gamma>0$, outside a set of lists of probability $`\exp(-\Omega_\gamma(m))`$, at least half the signings have $R\le\gamma m$ by Markov's inequality. Classify these signings by the set of exceptional slots and their signs. There are at most

~~~math
         \sum_{r\le\gamma m}\binom mr 2^r
                    \le \exp(O(\gamma\ln(1/\gamma))m+o(m))
~~~

classes. Take a largest class. All remaining groups have two slots and require opposite adjusted signs. Imposing ordinary balance on their choices prescribes one particular binomial level on the pairs of unequal original positions. If there are $l$ such pairs, the required imbalance of the $l$ independent fair signs has absolute value at most $\gamma m$, since the exceptional signs provide the only other contribution. This level is feasible by nonemptiness. Its proportion is at least $\exp(-O(\gamma m)-O(\ln(2m)))$. For instance the log loss from the central entropy is at most the absolute imbalance times $\ln2$ by concavity of binary entropy, with factorial errors $O(\ln(2m))$.

Thus the class occupies this much of a coset of the sign cube, with the exceptional signs fixed. Cauchy–Schwarz within the coset bounds its energy below by its size cubed times that proportion. Its size is at least $`N_I\exp(-O(\gamma\ln(1/\gamma))m-o(m))`$. Letting $\gamma$ decrease proves (8).

### The four possible ranks

Under failure use the [short block estimate (3)](the-threshold-for-intersections-of-zero-subrelation-sums.md#what-a-short-block-costs). We may condition the position law on any permutation-invariant event of probability $\exp(-o(S))$. On this changed law,

~~~math
          \mathsf H(I)=m\ln n-o(S),\qquad
          \mathbb E\ln N_I=m\ln2-S+o(S).                             \tag{10}
~~~

Indeed take two returning balanced signings independently given the positions. The [above-threshold argument](the-threshold-for-intersections-of-zero-subrelation-sums.md#above-the-threshold) gives full active rank two up to $o(n)$ sites in mean, so (3) there bounds the joint word entropy above by $m\ln(4n)-2S+o(S)$. Given the event, the joint entropy is exactly twice that of a single signed word minus $\mathsf H(I)$. The single signed word has entropy $m\ln(2n)-S+o(S)$ by uniformity on the restricted experiment. This proves both assertions.

Now given $I$ take a uniform quadruple counted by $`E_I`$, forming a word $W$ of positions and sign quadruples. It has entropy $`\mathsf H(I)+\mathbb E\ln E_I`$. The proof of the short block estimate applies to this word. Indeed the entropy lower bound $m\ln n-O(S)$ used to find a block follows from (10). The conditional next-position law after an $o(S)$ prefix is close to uniform in mean total variation by (10), since the extra prefix signs cost $o(S)$. These steps require no uniformity of the first sign of this quadruple.

At each site the possible vectors of four signs of product one lie on four mutually orthogonal lines, with two opposite vectors on each. If the active vectors have rank $j$, there are therefore at most $2j$ active vectors. Inactive mass is $o(1)$ and the fraction of sites without any active vector is $o(1)$ in mean. All four sums vanish. Substituting the letter entropy bound and the rank cost in (3) of that note and using (10) gives

~~~math
                  \mathbb E\ln E_I
                   \le \max_{1\le j\le4}\{m\ln(2j)-jS\}+o(S).
~~~

Subtract this from three times the second identity of (10). For the rate in (9), ranks $1,2,3,4$ respectively give $`2(L_0-a),L_0-a,\ln(4/3),a`$. The smallest gives the claimed lower bound in expectation. The upper bound follows from $`E_I\ge N_I^2`$ and $`E_I\ge N_I^4/2^m`$. Both bounds hold after any permitted conditioning. A fixed violation on an event of probability $\exp(-o(S))$ would contradict the corresponding bound in expectation there. Since the statistic is permutation-invariant this proves both outer bounds with exponential tails.

### A weighted count of pairs

We now show the reverse bound at $\ln(4/3)$ throughout the middle range. This step uses the special form of the sign cube sets. For fixed positions $I$ let $N(J)$ count balanced returning signings using exactly the slots in $J$, including $N(\varnothing)=1$. Put $`N=N_I>0`$ and

~~~math
                   F=\sum_{J\subseteq[m]}4^{m-|J|}N(J).
~~~

There is a finite inequality at every input,

~~~math
                       \boxed{\displaystyle
                  Q_I\ge (9/4)^m N/F.}                               \tag{11}
~~~

Indeed count triples $`a,b,c\in A_I`$ having no slot at which all three signs agree. On such triples $abc=-(a+b+c)$ coordinatewise as integers, so $`abc\in A_I`$. If $b,c$ agree exactly on $J$, the restriction of $b$ to either side separately balances and returns, by taking the half-sum and half-difference. The field has odd characteristic. Conversely such a choice gives both $b,c$. Now $a$ must oppose $b$ on $J$ and is an arbitrary balanced returning signing off $J$. Thus

~~~math
 \begin{aligned}
        E_I&\ge\sum_J N(J)N(J^c)^2,
        \\ E_I F&\ge\left(\sum_J N(J)N(J^c)2^{|J^c|}\right)^2
                  =\left(\sum_{b,c\in A_I}2^{d_H(b,c)}\right)^2 .
 \end{aligned}
~~~

Here $`d_H`$ denotes Hamming distance and the second line is Cauchy–Schwarz. Expand $`2^{d_H(b,c)}=(3/2)^m\prod_l(1-b_l c_l/3)`$. The odd terms vanish by antipodal symmetry and the even terms sum to nonnegative multiples of squares. The empty term gives $(3/2)^m N^2$, proving (11).

Now put independent digits of probabilities $2/3,1/6,1/6$ on $0,1,-1$ respectively at the slots of $I$. Then $F/6^m$ is the probability of a balanced zero sum. For $a\le\ln(3/2)$ the [critical sampling bound (6)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#lower-bounds-inside-any-deterministic-set) gives for independent uniform positions, at each fixed tolerance $\epsilon>0$,

~~~math
                 \Pr\{\ln F>m\ln6-S+\epsilon S\}
                          \le\exp(-\Omega_\epsilon(S)).               \tag{12}
~~~

Indeed at order infinity the scalar cost per slot is $\min(a,-\ln(2/3))=a$. Ignore sign balance for the upper bound. The full interval case follows directly by the full sample version in that proof, or by using [the critical sample theorem (2)](critical-samples-with-several-simultaneous-linear-images.md#the-cost-of-a-vector-on-one-row) at stride $n$, coupling to sampling without replacement after deleting $o(S)$ repeated positions in mean. Changing a slot costs at most $\ln3$ in min-entropy, so bounded differences gives the exponential tail.

Equation (10) transfers (12) to the position law proportional to $`N_I`$, still with exponential tails. Indeed a violation on a subsequence of probability $\exp(-o(S))$ under that law would give, by conditioning on it, a position law of divergence $o(S)$ from independent uniform positions, impossible by (12). Similarly (10) gives $`\ln N_I=m\ln2-S+o(S)`$ with exponential tails. Substitution in (11) yields $`Q_I\ge (3/4)^m\exp(-o(S))`$ in the same sense. Combined with the preceding bounds this proves (9) in all cases.

In particular at any fixed $m/S$ strictly between $1/\ln(3/2)$ and $1/\ln(4/3)$, typical lists under failure nearly attain the finite inequality (11) in the exponent. A contradiction could come from exponential slack in either the weighted pair sum or Cauchy–Schwarz on enough such lists. We have not established this slack.
