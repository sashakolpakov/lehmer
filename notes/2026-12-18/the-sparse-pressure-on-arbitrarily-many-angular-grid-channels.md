# The sparse pressure on arbitrarily many angular grid channels

For a nontorsion algebraic unit $\alpha$ put $H=\ln M(\alpha)$. Integrate with Haar probability on the character torus of $\mathbb Z[\alpha]$, and write $y_j$ for the angle in radians of a character at $\alpha^j$. Use the pressure

~~~math
      P_\alpha(t)=\lim_{n\to\infty}\frac1n\ln
                  \int\exp\left(t\sum_{j=0}^{n-1}\cos y_j\right)
                       \qquad(t\ge0).
~~~

The width limit is taken at each fixed unit. Consider a sequence with $H\to0$ and a nonempty conjugation-invariant list of $r$ distinct expanding conjugates $\alpha_i$. Write

~~~math
      h_i=\ln|\alpha_i|,\qquad h=\sum_{i=1}^r h_i,\qquad
      a_i=r h_i/h.
~~~

**Theorem.** Suppose that for some integer $m\ge1$ the selected roots have the form

~~~math
     \alpha_i=\exp(2\pi\mathrm i k_i/m)\,
                     \exp\big((a_i+\mathrm i w_i)h/r\big),
     \qquad k_i\in\mathbb Z,\qquad w_i\in\mathbb R ,
~~~

~~~math
         \Delta=mh/r\to0,\quad\ln(2+\max_i |w_i|)=o(\ln(1/\Delta)),\quad
        \max_{b\bmod m}\sum_{i:k_i\equiv b\bmod m}a_i\le C.           \tag{1}
~~~

Here $C$ can be fixed. We can also allow $C\ge1$ to grow, provided that with $Y=\ln(1/\Delta)$ we have

~~~math
          C^2\ln Y+C\ln(2+\max_i|w_i|)=o(Y).                         \tag{1a}
~~~

Then

~~~math
             \boxed{\displaystyle
                P_\alpha(h)=o(h),\qquad
                P_\alpha(t)\le(t-h)_++o(h)\quad(t\ge0).}              \tag{2}
~~~

There is **no upper bound on $r$**. For example, the hypotheses allow any $m=o(r/h)$ with angular errors bounded by a constant times $h/r$, provided the log mass in each cell is at most $Ch/r$. Several conjugates can use the same cell, with arbitrarily small mutual separation. There is no positive lower bound required on the $a_i$. The same result holds for a contracting list by inversion and reversal of the word.

If $h/H\to1$ this gives $P_\alpha(H)=o(H)$ and, locally uniformly for $\lambda\ge0$,

~~~math
        P_\alpha(\lambda H)/H\longrightarrow(\lambda-1)_+,\qquad
        0\le\frac{\ln Z_n(\lambda H/2)}{nH}
                       \le(\lambda-1)_++o(1)\quad\text{at every width}.
~~~

Here $Z_n(z)$ sums $`z^{|\mathrm{supp}\,v|}`$ over signed words $`v\in\{0,\pm1\}^n`$ returning at $\alpha$. These consequences use the [pressure bounds by Fourier inversion and binary collisions](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients). We use that pressure is increasing, nonnegative and 1-Lipschitz by the [boundary argument](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations).

The [growing-list argument](the-sparse-pressure-from-a-growing-list-of-conjugates.md) selects a full set of independent times in one short part of a block. Here the selected times can be spread over the entire block and their number can be smaller than $r$. During the block a subspace of previously selected directions grows under the flow of the expanding conjugates. The volume of the columns already selected accounts for the expansion in that subspace. The probability of omitting events in the other directions accounts for the remaining expansion. A separate counting argument makes the latter bound compatible with integrating over the selected times.

## Coordinates and Poisson points

First assume $a_i\ge c=c_0/C$ with fixed $0<c_0\le1$. Constants can depend on $c_0$. Conjugate roots have opposite grid residues and opposite $w_i$ for small $h$, since the angular errors are $o(1/m)$. Work on the $r$-dimensional real Euclidean space of complex tuples respecting conjugation, with norm given by the ordinary sum of squared absolute values. We describe complex matrices commuting with this conjugation. Their complex traces agree with the real traces on this space.

Put $A_0=\mathrm{diag}(a_i+\mathrm i w_i)$ and for $0\le b<m$ set

~~~math
    u_b^0=\left(\sqrt{a_i/r}\exp(-2\pi\mathrm i k_i b/m)\right)_i,
    \qquad G_0=\frac rm\sum_b u_b^0(u_b^0)^* .
~~~

By grid orthogonality $G_0$ is block diagonal over common residues, with entries $\sqrt{a_i a_j}$ in each block. Introduce the positive definite matrix

~~~math
           Q=2\int_0^\infty e^{-sA_0}G_0 e^{-sA_0^*}\,ds .
~~~

Indeed inside each residue block the entries of $A_0$ on the diagonal are distinct, since the conjugates are distinct. A vector of zero quadratic form gives a vanishing linear combination of exponentials of those distinct parameters. Differentiating at zero gives a Vandermonde system, so the vector vanishes. No estimate on the condition number of $Q$ is needed.

Let $S=Q^{-1/2}$ and put $A=SA_0S^{-1}$, $`B=(A+A^*)/2`$, $u_b=Su_b^0$. Integrating a derivative gives $`A_0Q+QA_0^*=2G_0`$. Consequently $B=SG_0S$ and

~~~math
      \|u_b\|=1,\qquad \frac r m\sum_b u_bu_b^*=B,\qquad
      \mathrm{tr}\, B=r,\qquad 0\preceq B\preceq CI .                 \tag{3}
~~~

For the norm assertion, $S$ is block diagonal and within each block the dependence on $b$ is just a scalar phase. Thus the norm is independent of $b$ and its square is one by taking traces. Each block of $B$ has rank one with trace the sum of the $a_i$ there, at most $C$ by hypothesis. These identities are the reason to change coordinates before estimating volumes.

We have $`\|e^{sA}\|\le e^{Cs}`$ and $`\|e^{-sA}\|\le1`$ for $s\ge0$ by differentiating squared norms and using (3). Also

~~~math
 \|A\|\le \max_i|w_i|+O(C^3),\qquad
 \|e^{-sA}\|\le e^{-cs/2}\quad(s\ge R_0),\qquad \|A^{-1}\|=O(R_0)
~~~

with $R_0=C'(1+C)^6$ for a sufficiently large constant depending only on $c_0$. Indeed a residue block has size at most $C/c=O(C^2)$. In a unitary triangularization of that block each entry strictly above the diagonal is at most $2C$ in modulus by the Hermitian part bound. This gives the norm estimate. In the exponential the expansion by successive insertions of the strictly upper triangular part between diagonal exponentials terminates before the block size. The term with $j$ insertions is bounded by $e^{-cs}(C''C^3s)^j/j!$ by integrating over ordered times. The sum has log at most $-cs+O(C^2\ln(2+C^3 s))\le-cs/2$ for $s\ge R_0$. Integrating, using contractivity before $R_0$, gives the inverse bound.

Take independent Poisson counts of mean $h$ at the sites $j=0,\ldots,n-1$, giving each event an independent uniform sign. Write $X_j$ for the sum of its site's signs. The characteristic function at that site is $\exp(h(\cos y-1))$, so

~~~math
      P_\alpha(h)=h+\lim_{n\to\infty}\frac1n
                      \ln\Pr\left(\sum_{j=0}^{n-1}X_j\alpha^j=0\right).
                                                                         \tag{4}
~~~

Reversing the digits preserves their law. A return implies vanishing at all selected conjugates, and we can use the reversed weights $\alpha_i^{-j}$ after scaling the equations. Taking scaled times $s=jh/r$ and multiplying coordinate $i$ by $\sqrt{a_i/r}/(a_i+\mathrm i w_i)$ before applying $S$, the contribution of an event in channel $b=j\bmod m$ becomes

~~~math
                        \pm A^{-1} e^{-s A} u_b .
~~~

The time step in each channel is $\Delta=mh/r$. Choose

~~~math
      D_0=\frac{Y}{10(C+1)},\qquad
      K=\left\lfloor\sqrt{\frac{C D_0}{\ln D_0}}\right\rfloor,
      \qquad T=\Delta\lceil D_0/(K\Delta)\rceil,\qquad D=KT .
~~~

Use full blocks of scaled length $D$ and divide each into $K$ chunks of length $T$. All boundaries occur at multiples of $\Delta$. By (1a) we have $C\ln D_0=o(D_0)$. Thus $D\sim D_0\to\infty$, $\ln D=o(T)$, $CT=o(D)$, $C=o(D)$ and

~~~math
         \ln(2+\|A\|)=o(D),\qquad \Delta e^{CD}\to0
                              \quad\text{exponentially in }D.          \tag{5}
~~~

Within each block, replace each event time by an independent continuous uniform time on its cell $[j'\Delta,(j'+1)\Delta)$ relative to the block start, where the original time lies. This gives independent Poisson processes of intensity $r/m$ in the channels. Indeed each cell in each channel has an independent Poisson count of mean $h$, and $h/\Delta=r/m$. We will bound explicitly the effect of the change in times.

## Keeping a bounded operator after discarding few events

The ratio $m/r$ may be large, so we control the columns actually sampled. Write $R=rD$, the expected count in one block, and $J=\lceil4R/\ln D\rceil$. Call a block bad if it contains more than $10R$ events or fails the following assertion. One can freeze at most $J$ individual events so that for the remaining events

~~~math
                     \left\|\sum_j u_{b_j}u_{b_j}^*\right\|
                                \le (1+40C)D^3 .                     \tag{5a}
~~~

We claim that the bad probability is at most $e^{-3R}$ eventually. The count tail is at most $e^{-8R}$ by the exponential moment at parameter one. Given the count, in a random ordering the channels are independent and uniform, so the next column $u$ has $`\mathbb E uu^*=B/r\preceq CI/r`$ by (3).

Start with $S=0$ and $b=D^3$. We keep $S\prec b I$ and $\mathrm{tr}(bI-S)^{-1}\le r/D^3$. For each new column put

~~~math
                \gamma=4CD^2/r,\qquad G=((b+\gamma)I-S)^{-1}.
~~~

Freeze the event if either $`u^*Gu>1/2`$ or $`u^*G^2u>(\gamma/2)\mathrm{tr}(G^2)`$. The conditional probability of freezing is at most $2C/D^3+1/(2D^2)\le D^{-2}$ by the trace bound and Markov. Otherwise add $`uu^*`$ to $S$. Increase $b$ by $\gamma$ in both cases. Indeed in the addition case the updated inverse exists and is positive definite by $`u^*Gu<1`$. Its trace exceeds $\mathrm{tr} G$ by

~~~math
                 \frac{u^*G^2u}{1-u^*Gu}
                  \le\gamma\mathrm{tr}(G^2)
                  \le\mathrm{tr}\big((bI-S)^{-1}-G\big),
~~~

where $b,S$ on the right are the old values. This is the rank-one inverse identity followed by comparison on eigenvalues. Thus both conditions persist and after at most $10R$ events we have (5a). If the number of events suffices to choose $J$ of them, the chance of at least $J$ freezes is at most

~~~math
       \binom{\lfloor10R\rfloor}{J}D^{-2J}
           \le \left(\frac{10\mathrm e R}{J D^2}\right)^J
           \le e^{-5R}
~~~

eventually, by the conditional probability bound on any prescribed choices. This proves the claim since failure of (5a) after any allowed deletion forces failure in the random ordering. The assertion defining a good block depends only on the original discrete data.

## The box containing one block

Freeze entire bad blocks and the final partial block. In good blocks choose individual frozen events as above. Their original contributions will be absorbed in the target. We will pay for all choices of the frozen list at the end.

Consider the remaining events in one good block. Move the time origin to the start of that block and multiply the equations by $e^{DA}$. For times $s$ relative to this origin the columns of the current block are now $\pm f(s)u_b$ with

~~~math
              f(s)=A^{-1}e^{(D-s)A}.
~~~

For any subset of the remaining events and real weights $|d_j|\le l$, (5a) bounds the norm of the column operator. Thus

~~~math
       \left\|\sum_j d_j u_{b_j}\right\|\le l U,\qquad
       U=\sqrt{10(1+40C)}D^2\sqrt r ,
~~~

since the coefficient vector has norm at most $l\sqrt{10rD}$. For differentiable matrix weights $g(s)$ on $[a,b]$ the corresponding bound is

~~~math
       \left\|\sum_j d_j g(s_j)u_{b_j}\right\|
            \le l U\left(\|g(a)\|+\int_a^b\|g'(s)\|\,ds\right).      \tag{6}
~~~

Expand each matrix from the left endpoint and use the subset bound under the integral.

Each later good block has relative times $D+s$ in an interval $jD\le s\le(j+1)D$ with $j\ge0$. Using (6) with $g(s)=A^{-1}e^{-sA}$ bounds the sum of contributions of **all** later good blocks by $O(UR_0^2)$. Indeed $`\int_0^\infty\|g'(s)\|\,ds=O(R_0)`$ and $`\sum_{j\ge0}\|g(jD)\|=O(R_0^2)`$ by contractivity through $R_0$ and the exponential bound thereafter. Conditioning on all frozen data and on earlier blocks, a return requires the current unfrozen sum to lie in a translated ball of radius $O(UR_0^2)$. The center does not depend on the unfrozen digits of the current or later blocks.

Moving the current times within their cells changes the sum by at most

~~~math
                \Delta U(1+D\|A\|) e^{CD}=o(\sqrt r).
~~~

Indeed integrate along the straight paths of the times from their original to their new values. At each interpolation parameter apply (6) with $g=f'$ and with signed time displacements of size at most $\Delta$. Use (5) for the last estimate.

We also replace $f$ by a real linear operator polynomial $p$ of degree $d$ such that

~~~math
       \sup_{[0,D]}(\|p-f\|+\|p'-f'\|)\le e^{-4D},\qquad
                         \ln(d+1)=o(D).                              \tag{7}
~~~

Truncate the exponential series in $(D-s)A$ after degree $`d=\lceil 20(1+\|A\|)D\rceil`$ and multiply by $A^{-1}$. For the derivative the series for $-e^{(D-s)A}$ is retained up to degree $d-1$. The tails satisfy (7) by $j!\ge(j/\mathrm e)^j$ and a geometric sum, using $`\|A^{-1}\|=O(R_0)=D^{O(1)}`$. By (6) the extra error is at most $U(1+D)e^{-4D}=o(\sqrt r)$.

Consequently, at the new continuous times it suffices to bound the probability that

~~~math
                \sum_j \varepsilon_j p(s_j)u_{b_j}
                       \in y+\mathcal B(0,W\sqrt r),\qquad
                     \ln W=o(D),\quad W\ge1 .                        \tag{8}
~~~

We may take $W=1+C' R_0^2 U/\sqrt r$ with a sufficiently large constant $C'$. Below the target $y$ is arbitrary. We bound (8) for a fresh independent process on all channels. We justify this use of the unrestricted probability when summing over the frozen lists at the end.

## Selecting times and measuring their volume

Denote the intensity measure of the signed Poisson process in one block by $\mu$. For each channel it is $`(r/m)\,ds`$ times uniform probability on signs. Hence

~~~math
                        \mu(\mathrm{all})=rD .                         \tag{9}
~~~

Put $C_1=C+1$ and $\epsilon=e^{-20 C_1 T}$. For an event at time $s$ in channel $b$ use its direction

~~~math
             v_b(s)=-e^{-(D-s)A}p'(s)u_b,\qquad
                     \|v_b(s)-u_b\|\le e^{-4D}.
~~~

Process all events in time order, with ties a null set. At time $s$ let $P_s$ project orthogonally onto the span of

~~~math
               e^{(s-s_j)A}v_{b_j}(s_j)
                   \quad\text{for earlier selected events }j .
~~~

Start with the zero span. Select an event exactly when $`\|(I-P_s)v_b(s)\|>\epsilon`$. Each selection increases dimension, so the selected list has length $k\le r$. Every other event satisfies $`\|(I-P_s)u_b\|\le2\epsilon`$. The path $P_s$ is determined by the selected list alone.

Set

~~~math
                     G=\int_0^D\mathrm{tr}(B P_s)\,ds .
~~~

The $k$-dimensional volume of the columns $\varepsilon_j p'(s_j)u_{b_j}$ at the selected times is at least

~~~math
                            \epsilon^k e^G .                          \tag{10}
~~~

To see this, transport the selected vectors forward as they arrive. Each new column multiplies the volume by its distance from the existing span. Between selections a matrix of transported columns $V$ satisfies $V'=AV$. Differentiating $`\frac12\ln\det(V^*V)`$ gives $`\mathrm{tr}(B V(V^*V)^{-1}V^*)=\mathrm{tr}(B P_s)`$. At time $D$ the final columns agree with the displayed derivatives up to sign. Empty volume is one.

We must also count the unselected events. Their admissible channels depend on the selected times. For the probability estimate we need a set containing almost all unselected events which can be specified without those times.

## Certifying the allowed unselected events

In each chunk, starting at time $a$, use a list of at most $3r$ unselected events as witnesses. From those witnesses alone we construct a measurable set of events $\mathcal T_a$ in the chunk. We show the witnesses can be chosen so that all the other unselected events lie in $\mathcal T=\bigcup_a\mathcal T_a$ and

~~~math
                 \mu(\mathcal T)\le G+o(rD) .                         \tag{11}
~~~

The error is uniform over configurations. This lets us integrate the other unselected events before varying the selected times.

For an event in this chunk put $x=e^{-(s-a)A}u_b$, so $`\|x\|\le1`$. Write

~~~math
         \xi=e^{-5C_1 T},\qquad \zeta=e^{-2C_1 T}.
~~~

Start with the matrix $M=\xi^2 I$. Whenever an unselected event in this chunk that has not yet been chosen as a witness has

~~~math
                    x^*M^{-1}x>(\zeta/\xi)^2 ,
~~~

add it to the witnesses and replace $M$ by $`M+xx^*`$. Continue until no further choice is possible. Each step multiplies the determinant by at least $e^{6C_1 T}$. After $l$ choices the determinant relative to its initial value is at most $(1+l/(r\xi^2))^r$, by the arithmetic-geometric mean inequality for eigenvalues and the trace bound. At $l=3r$ these two estimates contradict one another for large $T$. Thus fewer than $3r$ choices suffice.

Let $\mathcal T_a$ consist of all allowed events in the chunk with $`x^*M^{-1}x\le(\zeta/\xi)^2`$ for the final $M$. The witness list alone specifies it, in any order. It contains all remaining unselected events.

For the estimate on its measure let $V_a$ be the span of **all** directions selected before the end of the chunk, transported to time $a$, including by backward transport for those selected within the chunk. Write $Q$ for orthogonal projection onto its perpendicular space. Every unselected event in the chunk has $`\|Qx\|\le2\epsilon`$. Indeed the earlier selected span at the event time is contained in $e^{(s-a)A}V_a$ and the backward transport is contractive. Applying this also to the witnesses gives

~~~math
              \mathrm{tr}(QMQ)\le r\xi^2+12r\epsilon^2\le2r\xi^2 .
~~~

Enlarge $V_a$ to $V'_a$ by adding the eigenspaces of $QMQ$ of eigenvalue above $\xi^2 e^{C_1 T}$. The increase in dimension is at most $2r e^{-C_1 T}$. For any event of $\mathcal T_a$ the distance from $x$ to $V'_a$ is at most $\zeta e^{C_1 T/2}$. In fact for any unit vector $v$ perpendicular to $V'_a$,

~~~math
       |v^*x|\le (v^*M v)^{1/2}(x^*M^{-1}x)^{1/2}
                    \le \xi e^{C_1 T/2}\,\zeta/\xi .
~~~

Transporting forward, $u_b$ is within $e^{-C_1 T/2}$ of $e^{(s-a)A}V'_a$, since $`\|e^{(s-a)A}\|\le e^{CT}`$. Write $P'_s$ for projection onto this last space. At each time in the chunk, (3) gives

~~~math
   (1-e^{-C_1 T})\,\frac r m
      \#\{b:(s,b)\text{ allowed by }\mathcal T_a\}
           \le \sum_b\frac r m \|P'_s u_b\|^2
           =\mathrm{tr}(B P'_s).
~~~

Signs do not enter membership. The enlarged space contains the current selected span and its extra dimension is at most $k_a+2r e^{-C_1 T}$, where $k_a$ is the number of selections within this chunk. Therefore the trace on the right is at most $\mathrm{tr}(B P_s)+C(k_a+2r e^{-C_1 T})$. Integrating and using $\sum_a k_a\le r$ gives

~~~math
                 \mu(\mathcal T)\le
                   G+O(CrT+CrD e^{-C_1T})=G+o(rD).
~~~

This proves (11). In the proof of the measure bound we used the selected times, but membership in $\mathcal T$ uses only the witnesses.

## Integrating the selected times

We show that (8) has probability at most $\exp(-rD+o(rD))$. For every realization satisfying (8) there is a selected list of $k\le r$ events and a disjoint witness list of $l\le3rK$ events with the following two properties.

* The remaining events lie in the set $\mathcal T$ specified by the witnesses.
* The derivative columns at the selected events have volume at least $\exp(\mu(\mathcal T)-o(rD))$, by (10), (11) and $k\ln(1/\epsilon)=O(CrT)=o(rD)$.

Use a deterministic uniform upper bound on the errors here. In the probability estimate we retain just these properties and (8), so the lists need not be reconstructed by any unique selection rule.

For fixed $k,l$, bound the probability by the expected number of such pairs of unordered lists. This amounts to integrating the two lists against $\mu^k/k!$ and $\mu^l/l!$, with an independent Poisson process of intensity $\mu$ for the remaining events. Indeed expand by the total number $k+l+j$ of events. Choosing the disjoint lists replaces the factorial denominator $(k+l+j)!$ by $k!l!j!$, giving this identity after summing over $j$.

Fix the witnesses first. The remaining process must have no events outside $\mathcal T$, at cost

~~~math
                       \exp(-\mu(\mathrm{all})+\mu(\mathcal T)).
~~~

Its points inside are independent of this event. Fix those points as well. All contributions in (8) except the selected events are now fixed. Fix the channels and signs of the selected events. We integrate over their times with **no ordering restriction**.

In a fixed real orthonormal basis, the volume bound on the derivative implies that some $k$ rows give an absolute minor at least

~~~math
              \binom{r}{k}^{-1/2}\exp(\mu(\mathcal T)-o(rD))
                        =\exp(\mu(\mathcal T)-o(rD)) .
~~~

This is Cauchy–Binet. Project (8) onto these rows. The image is required to lie in a ball of radius $W\sqrt r$ in $k$ dimensions. Its volume is at most $(C_0 W\sqrt{r/k})^k=\exp(o(rD))$ for $k\ge1$, by the ball volume formula and $k\ln(r/k)=O(r)$.

The projected map from the selected times is polynomial of degree at most $d$ in (7). Every point has at most $(d+1)^k$ real preimages with nonzero determinant. Here is an elementary bound valid even in the presence of singular fibers. For any finite list of nonsingular solutions of the $k$ polynomial equations, add a small nonzero multiple of $s_i^{d+1}$ to equation $i$. All listed solutions persist in disjoint neighborhoods by the implicit function theorem. The polynomial quotient by the perturbed equations has dimension at most $(d+1)^k$, since each exponent $d+1$ can be reduced using terms of lower total degree. Evaluations at distinct real solutions are linearly independent on the quotient by polynomial interpolation, which proves the claim.

The change-of-variables formula with multiplicity now bounds the Lebesgue volume of the time tuples with the required minor and with (8) by $\exp(-\mu(\mathcal T)+o(rD))$, since $k\ln(d+1)=o(rD)$. Equivalently, partition the nonsingular set into countably many disjoint measurable pieces on which the inverse function theorem applies and sum the ordinary change-of-variables estimates. The same bound holds after taking the union over the $\binom r k\le2^r$ choices of rows. It also holds for $k=0$, since in that case the volume condition itself requires $\mu(\mathcal T)\le o(rD)$.

The times in the selected-list integral have uniform law on $[0,D]$ after normalizing its intensity. Dividing the volume bound by $D^k\ge1$ preserves the estimate. Its term $-\mu(\mathcal T)$ cancels the positive term in the cost for the remaining process. The resulting bound is uniform in the witnesses. Reinstating the masses of the two list measures and summing, we obtain

~~~math
 \begin{aligned}
   \Pr\{\text{(8)}\}
        &\le e^{-\mu(\mathrm{all})+o(rD)}
          \left(\sum_{k=0}^r\frac{(rD)^k}{k!}\right)
          \left(\sum_{l=0}^{3rK}\frac{(rD)^l}{l!}\right)
        \\ &\le \exp(-rD+o(rD)) .
 \end{aligned} \tag{12}
~~~

Indeed (9) applies and the two sums together have log $O(rK\ln D)=o(rD)$ by the factorial bound. The errors are uniform in $r$.

## Combining blocks and removing the lower rate cutoff

Specify the bad block locations and freeze the final partial block. For each good block take a union bound over all possible frozen lists of at most $J$ individual events. Use the same Poisson counting identity as in (12) for each such list. With its original discrete times recovered from the cells and channels, the mass of its list measure, summed over allowed sizes, is

~~~math
               \sum_{j=0}^J (rD)^j/j!
           \le\exp\big(O(rD\,\ln\ln D/\ln D)\big)=e^{o(rD)} .
~~~

After integration against the list measure the remaining events have the unrestricted Poisson law. More precisely, fix the data of the bad blocks and of all frozen lists in this integral. If the lists certify (5a) and the count restrictions and the original sum returns, then (8) must hold in every good block for every choice of the auxiliary shifts. Its center depends on the fixed data and the original digits in earlier good blocks. Drop the certificate and count restrictions after imposing these necessary ball conditions. Successive conditioning on earlier blocks now gives the factor (12) per good block. This argument never assumes independence after conditioning on successful deletion.

Each bad block contributes at most $e^{-3rD}$ since its original data were integrated with the bad-block condition retained. Summing over the patterns bounds the return probability in (4) by

~~~math
          \left(e^{-rD+o(rD)}+e^{-3rD}\right)^{\lfloor nh/(rD)\rfloor}.
~~~

Indeed a block has $rD/h$ sites, and the last partial block was frozen without a test. Taking the width limit at each fixed unit proves $P_\alpha(h)=o(h)$ under the extra lower bound $a_i\ge c$.

Finally remove from the original list all indices with $a_i\lt \delta$, for fixed $0\lt \delta\lt 1/2$. The remaining contribution is $h'\ge(1-\delta)h$ and the remaining number $r'$ is at least $(1-\delta)r/C$. The new normalized rates are at least $\delta(1-\delta)/C$ and their sum in each cell is at most $C/(1-\delta)$. Keep the same grid and rescale the $w_i$ by $(r'/r)(h/h')$, and use $2C$ for the new cap. The new $\Delta$ is between $(1-\delta)\Delta$ and $C\Delta/(1-\delta)$, so its log reciprocal is $Y+O(1+\ln C)\sim Y$. Both (1) and (1a) persist, and the lower rate hypothesis holds with $c_0=\delta$. Applying the proof to the new list and using the Lipschitz bound gives $P_\alpha(h)\le o_\delta(h)+\delta h$. Let $\delta\downarrow0$ to obtain (2).

The angular hypothesis is still required by this proof. It gives both the identity (3) for the rate at which directions are selected and a perturbation small enough for the continuous time argument in (5)–(8). We have no reduction from arbitrary expanding lists to such a grid.
