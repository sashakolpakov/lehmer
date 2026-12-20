# Triangular phase matrices and the neutral conjugates of a Salem number

An upper triangular matrix with all entries above the diagonal equal to one can have norm of order its dimension. More generally we allow entries above the diagonal to be inner products of bounded vectors in a Hilbert space of **arbitrary dimension**. Such a term can be included in a test for exponential growth without any bound on its operator norm.

The main point is what happens when a small fraction of columns is erased. The unknown triangular contribution, after centering by the retention probability, can be described up to small error by a short list of corrections. The list uses only the **retained** sites for decoding. This is useful for neutral conjugates of algebraic units, since they give sums of rotations without decay.

## The triangular criterion

Use the [exact size and gap theorem](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-single-coefficient-in-the-prime-cycle) on the sequence forced by failure of exponential growth. At the $n$-bit prime $p$ the multiplier $x$ has order at least $n$. Write $k$ for the least even integer at least the base-two logarithm of the number of binary sums of the first $n$ powers. Choose a uniform $k$-set $S$ in $[0,n)$ with gaps greater than $g=\lfloor(1-\delta)n/k\rfloor$ for fixed $0<\delta<1$, on the line or including the wraparound gap. We have $k\to\infty$, $k=o(n)$. A successful signing $e$ has

~~~math
           e_t\in\{\pm1\},\qquad
           \sum_{t\in S} e_t=0,\qquad
           \sum_{t\in S} e_t x^t=0\bmod p .
~~~

The probability that one exists is $e^{-o(k)}$.

Before sampling, fix an arbitrary real array $R$ indexed by the ambient sites and real Hilbert vectors $w_s,u_t$ of norms at most $C$. Put

~~~math
       E_{st}=R_{st}+\mathbf1_{t>s}\langle w_s,u_t\rangle .
~~~

Use a subscript $S$ on a matrix for restriction to those rows and columns. Write $`\|R_S\|`$ for the Euclidean operator norm and $d(a,\mathbb Z)$ for distance to the nearest integer.

**Theorem.** For fixed $C\ge1$ and $0<\epsilon<1/2$ the following joint event has probability at most $e^{-c k}$, uniformly in all the indicated arrays.

* $`\|R_S\|\le C`$.
* At least $\epsilon k$ sites $s$ of $S$ satisfy $d(2R_{ss},\mathbb Z)\ge\epsilon$.
* Some successful signing $e$ satisfies $E_S e\in\mathbb Z^S$.

The last condition is automatic given success if

~~~math
                E_{st}\equiv c_s x^t/p\pmod1
~~~

for arbitrary frequencies $c_s$ fixed before sampling. Thus it suffices for growth to construct such decompositions satisfying the first two conditions outside exponentially small exceptional fractions of spaced sets at all sufficiently sparse eligible inputs. One may offer $e^{o(k)}$ choices of the arrays in advance. Constructing them in general remains open.

The [bounded operator test](bounded-operators-of-cyclic-phases-on-spaced-sets.md#a-more-general-statement) applies to a wider range of diagonal and off-diagonal behavior when the whole phase matrix has bounded norm. Here the diagonal separation is used in place of a second erasure.

## Erasing independent columns

Suppose the theorem fails. On a subsequence take a family of relative size $e^{-o(k)}$ witnessing all three conditions, choose one witnessing signing on each member, and draw a uniform member. We use the [conditional sign entropy after erasure](correcting-a-random-signed-set-with-all-gaps-protected.md#conditional-sign-entropy). After retaining each site of $S$ independently with probability $a=1-\xi$, for each fixed $0<\xi<1$ the retained set $J$ satisfies

~~~math
              \mathsf H(e|_J\mid J)=\mathbb E|J|\ln2-o(k).           \tag{1}
~~~

Indeed the cited suffix argument, also valid for line gaps by the [spacing counts and weights](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions), gives arbitrarily small entropy deficit on scale $k$ on uniform subcollections of a deterministic size arbitrarily close to $k$. Passing to a smaller uniform subcollection does not increase the deficit. This follows by restricting both the actual law and the comparison law with independent signs at the same positions, using data processing for relative entropy. The binomial size in (1) exceeds the first size only with exponentially small probability if that size is at least $(1-\xi/2)k$. Take the first deficit arbitrarily small to get (1), on further subsequences if needed.

We now condition on $S,e$ and use only the independent retention bits $I_t=\mathbf1_{t\in J}$. For each $s\in J$,

~~~math
      (E_J e|_J)_s
              =a(E_S e)_s + (R_S z)_s +\langle w_s,M_s\rangle ,
      \qquad z_t=(I_t-a)e_t,\qquad
                  M_s=\sum_{t\in S,\ t>s}z_t u_t .                  \tag{2}
~~~

In particular the first vector on the right belongs to $a\mathbb Z^J$. Rescaling the lattice avoids imposing any size bound on this vector. The mean squared norm of $R_S z$ is at most $C^2\xi k$.

## Describing the triangular error

Fix a small constant $\lambda>0$. Assume $\xi\le\lambda/(8C^2)$. We claim that the numbers $\langle w_s,M_s\rangle$ on $J$ admit approximations within $\lambda$ by a procedure that knows only $J$ and one integer $b_s$ per retained site, with

~~~math
                  \mathbb E\sum_{s\in J} b_s^2
                             \le 4 C^4 \xi k/\lambda^2 .            \tag{3}
~~~

Process sites in decreasing order. The decoder starts at $\widehat M=0$. At each retained site it uses $\langle w_s,\widehat M\rangle+\lambda b_s$ as its approximation and then updates

~~~math
                  \widehat M\longleftarrow
                  \widehat M+\lambda b_s w_s/C^2 .
~~~

The encoder sees the omitted sites too. At site $s$ compute $r_s=\langle w_s,M_s-\widehat M\rangle$ from data strictly above $s$. When $I_s=1$, set $b_s=0$ if $|r_s|\le\lambda$ and otherwise take a nearest integer to $r_s/\lambda$. The approximation has the claimed accuracy. Use no update at omitted sites.

The decrease in squared error against the current $M_s$ on any update is at least

~~~math
           C^{-2}\big(2\lambda b_s r_s-\lambda^2 b_s^2\big)
                          \ge \lambda^2 b_s^2/(2C^2).
~~~

For $|b_s|=1$ use $|r_s|>\lambda$, and for $|b_s|\ge2$ use the rounding error at most $\lambda/2$. When the true state next changes by $z_s u_s$, the expected cross term with the **pre-update** error vanishes by independence. There is also a cross term with the update, since the update uses $I_s$. On an update one has $I_s=1$, so $|z_s|=\xi$. The absolute value of this cross term is therefore at most

~~~math
                  2\lambda |b_s|\xi
                          \le\lambda^2 b_s^2/(4C^2)
~~~

provided $\xi\le\lambda/(8C^2)$, as we take throughout. The remaining expected squared increment is at most $\xi C^2$. Summing from the initial zero state and using nonnegativity of the final squared error gives (3).

For fixed $J$ the entire list of possible decoded vectors with $\sum b_s^2\le\gamma k$ has size at most

~~~math
             \exp\big(O(\gamma \ln(1/\gamma))k\big)                  \tag{4}
~~~

for small $\gamma>0$. Indeed weight each integer $b$ by $\gamma^{b^2}$, whose sum is at most $1+3\gamma$. This count is independent of both the dimension and the positions of the omitted sites.

## Decoding fair signs on selected rows

We give an estimate with constants depending only on $C,\epsilon$. Suppose a fixed $J$ has $`\|R_J\|\le C`$ and at least $\epsilon k/2$ sites with $d(2R_{ss},\mathbb Z)\ge\epsilon$. For all $a$ sufficiently close to one, every such site has $d(2R_{ss},a\mathbb Z)\ge\epsilon/2$ since $|R_{ss}|\le C$. There are $\nu,c_0>0$ such that for independent fair signs $\sigma$ on $J$, uniformly in $y\in\mathbb R^J$,

~~~math
              \Pr_\sigma\left\{
                    d(E_J\sigma-y,a\mathbb Z^J)\le\nu\sqrt k
                           \right\}\le e^{-c_0 k}.                    \tag{5}
~~~

In this formula distance in several coordinates is Euclidean.

To see this, put $b=\epsilon/8$. Choose a set $D$ of $l=\lfloor\omega k\rfloor$ of the separated sites so that the off-diagonal part $A$ of $R_D$ has squared Frobenius norm at most $b^2 l/256$. Here $\omega>0$ is a sufficiently small fixed constant. Indeed if there are $v$ separated sites, the mean over uniform choices is at most $C^2 l(l-1)/(v-1)$ since their entire submatrix has squared Frobenius norm at most $C^2v$. Also $`\|A\|\le2C`$.

Condition on the signs outside $D$, absorbing their contribution in the target. The independent signs on $D$ have $`\mathbb E\|A(\sigma|_D)\|_2^2\le b^2l/256`$. Except on a set of probability exponentially small in $l$,

~~~math
                        \|A(\sigma|_D)\|_2\le b\sqrt l/4 .
~~~

Indeed the norm is at most $b\sqrt l/8$ on a family of probability at least $3/4$. Hamming distance to this family is one-Lipschitz in each bit. By the bounded differences lower tail at zero its mean is $O(\sqrt l)$, and its upper tail at a sufficiently small fixed positive multiple of $l$ is exponentially small. Changing $h$ signs changes the norm by at most $4C\sqrt h$, proving the assertion.

Omit the contribution of $A$ and choose $\nu$ small enough that $\nu\sqrt k\le b\sqrt l/4$. On the event in (5) outside this exception the distance on $D$ is at most $b\sqrt l/2$. Thus at least $3l/4$ coordinates have individual distance at most $b$. But in decreasing order, at row $s$ the already exposed signs of $D$ determine the triangular part, and the remaining new term is $R_{ss}\sigma_s$. At most one choice has distance at most $b$, since $2b<\epsilon/2$. The count is stochastically dominated by a binomial with parameters $l,1/2$ by successive conditioning. Its upper tail at $3l/4$ is exponentially small. This proves (5).

## Comparison with the actual signs

Choose $\lambda<\nu/2$, then $\gamma$ so small that the list in (4) has size at most $e^{c_0 k/2}$. Now choose $\xi$ small enough for (3) and (5). With probability at least $1/2$, the retained set has at least $\epsilon k/2$ separated sites, the squared error $`\|R_S z\|_2^2`$ is at most $\nu^2 k/4$, and the list contains the decoded triangular error. This follows by Markov's inequality from the expected number of erasures, the bound after (2) and (3), decreasing $\xi$ if necessary. The submatrix automatically has norm $`\|R_J\|\le C`$.

Hence with probability at least $1/2$ the actual signs satisfy the event in (5) for some target from the list on a retained set meeting the hypotheses there. Given $J$, the fair sign probability of this same event is at most $e^{-c_0 k/2}$. This contradicts (1) by the relative entropy inequality on the event and its complement. This finishes the proof of the triangular criterion.

## The real and neutral components at a Salem number

Let $\beta=e^H$ be a Salem number tending to one. Write $\mathcal O=\mathbb Z[\beta]$. For a nonzero element $\alpha$ of its codifferent, meaning $`\mathop{\mathrm{Tr}}(\alpha\mathcal O)\subseteq\mathbb Z`$, let $\alpha_+,\alpha_-$ denote the embeddings at $\beta,\beta^{-1}$ respectively. Then along any such sequence

~~~math
        \inf_{\alpha\ne0\text{ in the codifferent}}
          \left(\sqrt{|\alpha_+\alpha_-|}
                         +\sum_{|\sigma\beta|=1}|\sigma\alpha|\right)
                                \longrightarrow\infty .              \tag{6}
~~~

Suppose the displayed expression stays bounded for some choice of elements. Since $\beta$ is a unit, multiply by a signed integral power of $\beta$ to put $\alpha_+$ in $[1/5,1/4]$ for late inputs. This preserves the expression and codifferent membership, so $|\alpha_-|$ remains bounded. Use the long reductions in the [exact size construction](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes) for these units. That proof uses only small log measure for its unit construction, then arbitrarily long reductions preserving every binary equality. In particular $nH/k\to\ln2$ and $H g\to(1-\delta)\ln2$. Every successful signing at a retained prime has zero signed sum at $\beta$.

Take the fixed entries

~~~math
    R_{st}=\begin{cases}
        \alpha_+\beta^{t-s}, & t\le s,
        \\ -\alpha_-\beta^{s-t}, & t>s .
       \end{cases}
~~~

The row and column sums of absolute values on $S$ are bounded by a geometric series uniformly since $Hg$ is bounded below. Thus $`\|R_S\|`$ is bounded by Cauchy–Schwarz. Its diagonal is separated as required. For $t>s$ add

~~~math
            -\sum_{|\sigma\beta|=1}
                         (\sigma\alpha)(\sigma\beta)^{t-s}.
~~~

This has a real Hilbert factorization with both squared norms at most the neutral sum in (6). Indeed give a coordinate to each embedding and split the coefficient modulus equally between the two factors by square roots. The remaining factors of modulus one separate into a function of $s$ and a function of $t$. Use the real part of the complex inner product, since conjugate terms pair. Now $E_{st}$ is congruent to $\alpha_+\beta^{t-s}$ modulo one by integrality of the trace of $\alpha\beta^{t-s}$. Consequently $E_S e$ is integral on every successful signing. This contradicts the triangular criterion because the success probability is $e^{-o(k)}$, proving (6).

For comparison, the [integral moment method](../../research/lehmer-mahler-measure/a-uniform-spectral-gap-for-positive-integral-moment-measures.md) already excludes bounded total variation for the symmetric trace weights. One can symmetrize the codifferent element by adding its image under $\beta\mapsto\beta^{-1}$, first multiplying by $\beta$ if needed to make that sum nonzero. Under the boundedness assumption after normalization both real embeddings stay bounded under this extra step. The resulting weights on the conjugates of $\beta+\beta^{-1}$ have integral power moments by the trace condition, so that method also gives the qualitative obstruction (6). The triangular criterion allows arrays without any trace formula or translation invariance, and uses only integrality on the successful signings in the finite experiment. A bounded choice in (6) across all Salem numbers near one would imply a gap. We do not obtain such a choice.
