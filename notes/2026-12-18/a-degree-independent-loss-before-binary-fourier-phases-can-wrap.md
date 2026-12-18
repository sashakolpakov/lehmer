# A degree-independent loss before binary Fourier phases can wrap

At an odd prime $p$, put $n=\lceil\log_2p\rceil$ and $v_j(h)=\langle hx^j/p\rangle$, where brackets denote the centered representative modulo one. Write $\psi(t)=-\ln|\cos(\pi t)|$ and $\ell(h)=\sum_{j<n}\psi(v_j(h))$. Thus $e^{-\ell(h)}$ is the magnitude of the Fourier coefficient of the ordinary fair subset sum. For a fixed nontorsion algebraic unit with minimal polynomial $P$ and measure $M>1$, define
~~~math
               L_*(M)=\frac{\pi^2}{8(M^2-1)}.
~~~

For **every** fixed $`0<L<L_*(M)`$ and all sufficiently long words, every phase sequence satisfying $P(S)v=0$ modulo one and having total loss at most $L$ satisfies the recurrence **over the reals in its centered representatives**. Here $S$ is the forward shift, and only recurrence rows supported inside the word are imposed. This holds for any signature. In particular at every prime root of $P$, the entire finite set $`\{\ell(h)\le L\}`$ obeys these linear equations. The required length may depend on $P,L$. Every unit with $1<M<2$ admits the common cutoff $L=1/4$.

For a bilateral nonzero orbit the action is at least $`L_*(M)`$. In the notation $H=\ln M$ this gives $`H L_*(M)\to\pi^2/16`$ as $H\downarrow0$. The preceding dimension-independent action estimate for the binary potential gave the lower constant $1/e$ in this limit. [Bilateral action and the high-repetition collision exponent](how-many-rare-binary-fourier-frequencies-fit-a-fixed-total-loss.md) · [Quadratic endpoint prediction at this width](../2026-12-13/the-mahler-measure-from-a-ratio-of-two-prime-cycle-laplacians.md)

## The last wrapped entry of a convergent real solution

Let $V$ be the real square-summable sequences given by linear combinations of the contracting root modes, with conjugate coefficients at complex pairs. If $e_0$ is the first standard vector, its orthogonal projection $c$ onto $V$ satisfies
~~~math
 a=\|c\|^2=c_0=1-M^{-2},\qquad |c_j|\le a .
~~~
Indeed in the Hardy space of square-summable Taylor coefficients the root modes are the evaluation kernels at the conjugates of the contracting roots. Their orthogonal complement consists of functions divisible in that space by the finite Blaschke product $B$ of these points. Multiplication by $B$ is an isometry. The projection of the constant function one onto its range is $\overline{B(0)}B$, and $|B(0)|$ is the product of the contracting moduli, namely $M^{-1}$ for a unit. Conjugation gives the real version. Evaluation at zero on $V$ thus has norm $\sqrt a$. Every forward shift preserves $V$ and contracts the norm, giving the bound on $c_j$. In particular every $w\in V$ satisfies
~~~math
             |w_j|^2\le (M^2-1)\sum_{i>j}|w_i|^2 .                  \tag{1}
~~~

Take a one-sided torus orbit of finite total loss. Its centered sequence is square summable since $\psi(t)\ge\pi^2\langle t\rangle^2/2$. The integer errors $P(S)v$ are square summable and have finite support. Beyond them $v$ solves the real recurrence and belongs to the span of the contracting modes there. This follows by inverting the fixed Vandermonde on successive blocks of $\deg P$ readings tending to zero. Extend this real contracting solution $w$ to the start. Since $P(0)=\pm1$, going backwards through the original equations gives $w_j\equiv v_j\bmod1$ everywhere. If some coordinate differs, let $j$ be the last such site. Then $|w_j|\ge1/2$, and (1) gives a lower bound of $`L_*(M)`$ for the loss strictly after $j$. In fact the site $j$ also contributes $\psi(w_j)$, so the refined threshold
~~~math
 \inf_{t\ge1/2}\left(\psi(t)+\frac{\pi^2t^2}{2(M^2-1)}\right)
~~~
works in this argument. Thus below $`L_*(M)`$ every one-sided orbit solves the exact centered recurrence. Restrict a bilateral orbit to any right half-line to deduce that its centered sequence solves the homogeneous recurrence on all integers. A homogeneous bilateral square-summable solution is zero.

If unbounded finite words of loss at most $`L<L_*(M)`$ had an integer error, pass to a sequence with that nonzero error fixed after translation. Its possible values form a finite set. An error at bounded distance from the left end yields a limiting one-sided orbit by compactness. At the right end use the reversed polynomial, whose measure is again $M$. If both distances diverge the limit is bilateral. Lower semicontinuity preserves the loss bound and excludes half-integer phase ambiguities. Each limit retains the nonzero error, contradicting the preceding result.

## A single finite-field frequency and ordinary growth

At any prime and any nonzero multiplier let
~~~math
 K_{p,x}(L)=L^{-1}\max_{\ell(h)\le L}\psi(h/p),\qquad
 J(t)=\tfrac12\big((1+t)\ln(1+t)+(1-t)\ln(1-t)\big),
~~~
with the continuous endpoint values for $J$. With $Y_n(x)$ the number of ordinary subset sums, one has
~~~math
 \frac{\ln Y_n(x)}n\ge J\left(e^{-L}\sqrt{\exp(2LK_{p,x}(L))-1}\right).
                                                                    \tag{2}
~~~
For a maximizing frequency, the magnitude of half the difference between the two conditional character means given the first bit is $|\tan(\pi h/p)|e^{-\ell(h)}$. This bounds their total variation distance from below. For equally likely inputs the information supplied by the observation is at least $J$ of that distance, by the binary decision error bound. In the chain rule for the information between the word and its sum, condition in order on the earlier bits and subtract their known contribution. The remaining sum, after dilation by $x^{-i}$, is a prefix of the original word. Its first-bit contrast at $h$ can only increase because fewer cosine factors remain. Summing over the positions proves (2), including the case $h=0$. [Single-character contrast and first-bit prediction](../../research/lehmer-mahler-measure/how-much-of-the-first-bit-a-single-character-detects.md)

For fixed $P$ with $1<M<2$ and $`0<L<L_*(M)`$, the statistic $K_{p,x}(L)$ has a limit $K_P(L)$ at all reducing roots, with
~~~math
           a\ \le\ K_P(L)\ \le\ -L^{-1}\ln\cos\sqrt{2aL},
               \qquad a=1-M^{-2}.                                  \tag{3}
~~~
In particular $K_P(L)=a(1+O(aL))$ when $aL$ is small, uniformly in the degree and signature. Thus one cutoff, such as $L=1/100$, suffices to read $1-M^{-2}$ within a fixed relative error at every fixed unit of measure below two. Equation (2) turns a positive reading into a positive exponential rate for the original sums at that prime.

The limiting maximum is $L^{-1}\max\psi(w_0)$ over $w\in V$ of total loss at most $L$ with all entries centered. An upper limit of finite maximizing frequencies gives such a one-sided orbit by compactness and the unwrapping theorem. Conversely scale a maximizer toward zero to get strict budget slack. The feasible stable vectors form a compact set by their square-norm bound and finite dimension. The loss is increasing along the centered rays. The scaled torus orbit can be approximated by prime-field characters with arbitrarily small fixed total squared phase error through all $n$ sites. In real trace coordinates, scale each side of the embedding box by $(\sum_{j<n}|\sigma\alpha|^{2j})^{-1/2}$. The trace-dual lattice of the kernel of evaluation at $x$ then has covolume comparable to $(pM^{-n}n^{-u/2})^{-1}$ in rescaled coordinates, with $u$ the number of neutral embeddings. The field norm bounds its first minimum below by a constant times the $`d`$th root of the covolume, where $d=\deg P$. Minkowski's second theorem bounds its covering radius above by a constant times the same root, which tends to zero. The definition of the scales bounds the total squared trace error. The approximations stay a fixed distance from half-integers and preserve the slack, by Taylor's theorem and $|\psi'|\ll_L\sqrt\psi$ there. [Trace coordinates and translated boxes](how-many-rare-binary-fourier-frequencies-fit-a-fixed-total-loss.md#counting-frequencies-with-one-error-string)

For the upper bound in (3), $\sum(\pi w_i)^2\le2L$ and evaluation has squared norm $a$. The resulting upper bound $\sqrt{2aL}$ on $|\pi w_0|$ is below $\pi/2$. For the lower bound put $\theta=\arccos(e^{-aL})$. Use the stable orbit with angles $\pi w_j=\theta c_j/a$. Since $|c_j|\le a$ and $-\ln\cos t$ has nonnegative even Taylor coefficients, its total loss is at most $(\sum c_j^2/a^2)(-\ln\cos\theta)=L$. Its first site alone contributes $aL$.

## Rank at a fixed cutoff and the number of ordinary sums

Let $r$ be the real rank of all the centered rows $(v_j(h))_{j<n}$ with $\ell(h)\le L$. At $L=1/4$, for **every** odd prime and every multiplier, the fair binary entropy and log support satisfy
~~~math
         \ln Y_n(x)\ \ge\ H(W_n)\ \ge\ (\ln2-0.0012)r .              \tag{4}
~~~
For reductions of each fixed nontorsion unit of measure below two this rank is exactly its degree for all sufficiently large $p$. In fact this last assertion holds at every fixed $`0<L<L_*(M)`$. Unwrapping puts all rows in the real $d$-dimensional recurrence space. In the rescaled trace coordinates used above, a fixed small neighborhood of zero supplies only rows of loss strictly less than $L$. Since the covering radius tends to zero, it supplies $d$ linearly independent vectors. This improves the earlier fixed-source upper bound on the rank and gives its value also at hyperbolic sources. [Earlier finite-rank estimate](../2026-12-16/the-rank-of-short-phase-readings-and-ordinary-subset-sums.md)

For (4) choose $r$ independent rows and $r$ pivot columns. The real matrix $A$ obtained in this way is invertible. For fair bits $\epsilon$ on the pivot columns set $Z=A(\epsilon-\tfrac12\mathbf1)$. The modular endpoint determines all readings $Z_i$ modulo one. Together with the integers $K_i=\lfloor Z_i+1/2\rfloor$ this recovers $Z$ and hence the $r$ bits. Thus the entropy of the pivot sum is at least $r\ln2-\sum_iH(K_i)$. Adding independent nonpivot bits cannot decrease this entropy.

Each row has sum of squares at most $2L/\pi^2$. Hoeffding's bound gives $\Pr(|K_i|\ge k)\le2\exp[-\pi^2(k-1/2)^2/L]$ for $k\ge1$. Write $s=\pi^2/(4L)$. The tail sum gives $\mathbb E|K_i|\le2e^{-s}/(1-e^{-8s})$. Comparing the law of $K_i$ with discrete probabilities proportional to $e^{-s|k|}$ gives
~~~math
 H(K_i)\le \ln\frac{1+e^{-s}}{1-e^{-s}}
              +\frac{2s e^{-s}}{1-e^{-8s}} .
~~~
This is less than $0.0012$ at $L=1/4$. At smaller cutoffs the loss per independent coordinate is $O((1+s)e^{-s})$.
