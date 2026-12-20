# The minimum through degree d from one binomial ratio

In the [opposite root experiment](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#a-limit-from-finite-rational-numbers), keep the degree cutoff fixed for both terms of a consecutive ratio. We give a finite comparison to the least log Mahler measure at that same cutoff. If those minima tend to zero, the **relative error** tends to zero as well.

## The ratio

For $d\ge2$ let $h_d$ be the minimum of $\ln M(\beta)$ over nontorsion algebraic units of degree at most $d$. It is positive and attained. Indeed the golden ratio supplies an upper bound $`h_*=\ln((1+\sqrt5)/2)<\ln2`$, the coefficients of the minimal polynomials of measure at most $`e^{h_*}`$ are bounded at fixed degree, and Kronecker's theorem excludes measure one.

For $j\ge1$ draw two polynomials $F,G$ of length $j$ using independent coefficients, each zero with probability $1/2$ and each sign with probability $1/4$. Put

~~~math
 \begin{aligned}
       a_{d,j}&=\Pr\{F,G\ne0\text{ and share a root of modulus }>1
                                      \text{ and degree }\le d\},
       \qquad a_{d,0}=1 ,
      \\ B_{d,m}&=2^{-m}\sum_{j=0}^m\binom mj a_{d,j},
          \qquad m=d^3,\qquad
       D_d=\frac{B_{d,m-1}}{B_{d,m}}-1 .
 \end{aligned}
~~~

Both the numerator and denominator use the **same** $d$. All the probabilities are finite rational numbers computable from polynomial gcds. The numbers $D_d$ have the following properties.

* The limit exists. A positive uniform gap is equivalent to $\lim D_d>0$.
* If $h_d\to0$, then $D_d\sim h_d$. In particular the forward drop $1-B_{d,m}/B_{d,m-1}=D_d/(1+D_d)$ is also asymptotic to $h_d$ in this case.
* Unconditionally, for all sufficiently large $d$,

~~~math
                \boxed{\displaystyle
                   D_d\gg\left(\frac{\ln\ln d}{\ln d}\right)^3 .}    \tag{1}
~~~

This is a positive drop at every sufficiently large degree. Its lower bound still tends to zero. A fixed positive lower bound even along an unbounded subsequence would settle the gap question.

## A finite estimate using a truncated Gaussian

Write $\Phi=\Phi_{\pi^2}$, where

~~~math
     J(s)=\int_{-1/2}^{1/2}e^{-s t^2}\,dt,\qquad
     \Phi(H)=\ln\frac{J(s)}{J(s+\pi^2)},\qquad
                      s=\frac{\pi^2}{e^{2H}-1}.
~~~

Write $h=h_d$, $f=\Phi(h)$, $m=d^3$, $K_d=\sum_{i=1}^d i(2\cdot3^i+1)^i$. For all sufficiently large $d$,

~~~math
 \boxed{\displaystyle
     |D_d-\tanh f|\le
       \sqrt{2\left(h-f+
              \frac{\ln(8K_d)+2d\ln(6m)}{m}\right)} .}             \tag{2}
~~~

Indeed, by the [Gaussian bound on collisions](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber), for every candidate $\beta$ the probability that one polynomial vanishes there, including the zero word, is at most $e^{-j\Phi(\ln M(\beta))}$. This is at most $e^{-jf}$ since $\Phi$ increases. A root under consideration is a unit, and every conjugate has modulus at most two by the geometric sum bound. Counting the possible minimal polynomials by their coefficients gives at most $K_d$ roots. Independence yields

~~~math
                         a_{d,j}\le K_d e^{-2jf}.                    \tag{3}
~~~

Conversely choose a minimizing unit and use a conjugate outside the disk. The [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) and Cauchy–Schwarz give vanishing probability at least $e^{-jh}(6j)^{-d}$ for each polynomial, since it is the difference of two binary words. Subtract $2^{-j}$ for the zero polynomial. For $m/8\le j\le m$ this subtraction costs at most half the lower bound, as $`h\le h_*<\ln2`$ and $d\ln(6m)=o(m)$. Therefore

~~~math
                 a_{d,j}\ge\tfrac14 (6m)^{-2d} e^{-2jh}
                                      \qquad (m/8\le j\le m).
~~~

The binomial law with success probability $`1/(1+e^{2h})\ge1/(1+e^{2h_*})>1/4`$ puts at least half its mass there eventually. We obtain

~~~math
                 S=\sum_{j=0}^m\binom mj a_{d,j}
                           \ge (6m)^{-2d}(1+e^{-2h})^m/8 .           \tag{4}
~~~

Let $\nu$ have masses $\binom mj a_{d,j}/S$, and $\pi$ be the binomial law with parameter $p=1/(1+e^{2f})$. By (3) and (4) the relative entropy satisfies

~~~math
        \mathrm{KL}(\nu\Vert\pi)
             \le\ln(8K_d)+2d\ln(6m)
                   +m\ln\frac{1+e^{-2f}}{1+e^{-2h}}
             \le\ln(8K_d)+2d\ln(6m)+m(h-f) .
~~~

The last inequality uses $0\le f\le h$ and the derivative of $\ln(1+e^{-2x})$ on the positive half-line. Lift each law to binary strings by making the string uniform at fixed weight. This preserves relative entropy and makes the second law a product. Subadditivity of entropy and the binary Pinsker inequality then give the lower bound $2m(\mathbb E_\nu j/m-p)^2$. Since binomial cancellation gives $D_d=1-2\mathbb E_\nu j/m$ and $1-2p=\tanh f$, this proves (2).

## The limit and the size of the error

Use $\rho=\sup_{\beta,j}\Pr(F_j(\beta)=0)^{1/j}$ with $|\beta|>1$, as in the [opposite root theorem](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#the-two-polynomial-parts). For any fixed $0<s<\rho$ there is a fixed algebraic unit of modulus greater than one for which the nonzero vanishing probability is at least $s^j$ for all large $j$. This follows from supermultiplicativity including the zero word, taking the limiting root strictly above $\max(s,1/2)$ and then subtracting $2^{-j}$. Its degree eventually qualifies. Thus $a_{d,j}\ge s^{2j}$ for all sufficiently large $j,d$, whereas always $a_{d,j}\le K_d\rho^{2j}$.

Consequently $S\ge(1+s^2)^m/2$ eventually. Comparing $\nu$ with the binomial law of parameter $\rho^2/(1+\rho^2)$ gives relative entropy at most $\ln(2K_d)+m\ln((1+\rho^2)/(1+s^2))$. Since $\ln K_d=O(d^2)=o(m)$, taking $s$ up to $\rho$ and using the same lower bound for relative entropy proves

~~~math
                  \lim_{d\to\infty}D_d=\frac{1-\rho^2}{1+\rho^2}.
~~~

In fact with $h_\infty=\inf_d h_d$ this gives

~~~math
          \tanh\Phi(h_\infty)\le \lim_{d\to\infty}D_d
                                   \le\tanh h_\infty ,
~~~

using $\Phi(0)=0$. Indeed $e^{-h_\infty}\le\rho\le e^{-\Phi(h_\infty)}$ by the same embedding and Gaussian bounds on each fixed unit. Points with no nonzero vanishing word only give $1/2$, smaller than $`e^{-h_*}`$. This also proves directly that the limit is positive exactly when the uniform gap holds.

If $h\to0$, the [Gaussian tail estimate (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md) gives

~~~math
         0\le h-f\ll\sqrt h\,e^{-\pi^2/(8h)} .
~~~

Combining with (2) yields

~~~math
            D_d=\tanh h+
                      O\left(d^{-1/2}+h^{1/4}e^{-\pi^2/(16h)}\right).
~~~

By [Dobrowolski's lower bound as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2), $h_d\gg(\ln\ln d/\ln d)^3$. Indeed that estimate holds at the actual degree for all sufficiently large degrees, the displayed function is eventually decreasing, and bounded degrees have a fixed positive minimum. Hence both errors are $o(h_d)$ when $h_d\to0$, proving the asymptotic and (1) in this case. If the minima have a positive limit, the positive limit of $D_d$ already gives (1).

## An unconditional estimate without any degree cutoff

For the probability $u_n$ of [opposite roots with both parts nonzero](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md), reveal $F$, discarding the sample if $F$ is zero. It has at most $n$ possible exterior roots, each of degree at most $n$. For the second independent part the same collision bound used in (3) gives, for large $n$,

~~~math
           u_n\le n e^{-n\Phi(h_n)}
             \le \exp\left(-c n
                      \left(\frac{\ln\ln n}{\ln n}\right)^3\right).
~~~

Here $\Phi(h)\sim h$ near zero and $\Phi$ increases. This gives a bound on the actual random polynomial without degree selection. The remaining issue is whether the factor multiplying $n$ in the exponent can be bounded below by a positive constant.
