package bdsky.evolution.speciation;

import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeInterface;
import beast.base.evolution.tree.TreeParser;
import beast.base.inference.parameter.IntegerParameter;
import beast.base.inference.parameter.RealParameter;

/**
 * @author Marcus Overwater
 */

@Description("Extends the sampled-ancestor birth-death skyline model to condition on " +
        "the times of sequentially sampled tips.")

public class JointTreeAndRho extends BirthDeathSkylineModel {
    public Input<Boolean> approximateMarginalLikelihoodInput =
            new Input<>("approximateMarginalLikelihoodInput", "Boolean, true if you want the approximate the marginal likelihood with a monte-carlo estimate, otherwise sample rho as part of the state space", false);

    public Input<IntegerParameter> numberOfMonteCarloSamplesInput =
            new Input<>("numberOfMonteCarloSamples","The number of samples in the Monte Carlo estimate of the marginal likelihood if approximateMarginalLikelihoodInput is true, default 1000", (IntegerParameter) null);

    public Input<Boolean> conditionOnAtLeastOneExtantInput =
            new Input<>("conditionOnAtLeastOneExtant", "If true, condition only on at least one individual " +
                    "being alive at the present, P(N_{t_k} >= 1), regardless of the number of extant tips. " +
                    "If false (default), condition on N_{t_k} >= n_k, the number of samples at the present.", false);

    protected double mlVar;
    private Boolean approxMarginal;
    private boolean conditionOnAtLeastOneExtant;
    private int numSamples;
    protected TreeInterface tree;

    @Override
    public void initAndValidate() {
        tree = treeInput.get();

// Collect the distinct leaf heights, sorted (smallest first). Distinct is required
// so that multiple tips sharing a time (e.g. contemporaneous/extant samples) collapse
// to a single rho-sampling time, matching one rho value per distinct sampling time.
        double[] leafHeights = tree.getExternalNodes().stream()
                .mapToDouble(Node::getHeight).distinct().sorted().toArray();

        StringBuilder leafTimeString = new StringBuilder();
        for (double leafHeight : leafHeights)
            leafTimeString.append(leafHeight).append(" ");
        rhoSamplingTimes.setValue(leafTimeString.toString(),this);

        approxMarginal = approximateMarginalLikelihoodInput.get();
        conditionOnAtLeastOneExtant = conditionOnAtLeastOneExtantInput.get();

        if (approxMarginal) {
            if (numberOfMonteCarloSamplesInput.get() != null) {
                numSamples = numberOfMonteCarloSamplesInput.get().getValue();
            }
            else {
                numSamples = 1000;
            }
        }

        reverseTimeArraysInput.setValue("true true true true true",this);// sets reverseTimeArraysInput to true for all time arrays
        conditionOnSurvival.setValue("false",this);
        super.initAndValidate();
    }

    // Computes the conditioning probability S_n(t) = P(N_{t_1} >= n_1, ..., N_{t_k} >= n_k).
    // With conditionOnAtLeastOneExtant, n_k is replaced by 1, i.e. P(N_{t_1} >= n_1, ..., N_{t_k} >= 1).
    public double calculateSurvivalProbability() {
        double[] ai = new double[totalIntervals];
        double[] bi = new double[totalIntervals];
        double[] P0 = new double[totalIntervals];
            for (int i = 0; i < totalIntervals; i++)
                ai[i] = Ai(birth[i], death[i], psi[i]);

            bi[totalIntervals - 1] = Bi(
                    birth[totalIntervals - 1],
                    death[totalIntervals - 1],
                    psi[totalIntervals - 1],
                    1.0,
                    ai[totalIntervals - 1], 1.0);

            for (int i = totalIntervals - 2; i >= 0; i--) {
                P0[i + 1] = p0(birth[i + 1], death[i + 1], psi[i + 1], ai[i + 1], bi[i + 1], times[i + 1], times[i]);

                bi[i] = Bi(birth[i], death[i], psi[i], 0.0, ai[i], P0[i + 1]);
            }

            P0[0] = p0(birth[0], death[0], psi[0], ai[0], bi[0], times[0], 0);

        // Base term is P(N_{t_k} >= 1) = 1 - alpha(t_k), the extinction computed above.
        double survivalProb = 1 - P0[0];

        double betaComp = 1.0; // 1 - beta, with beta initialised to 0
        double prevTime = 0.0;
        double removalProduct = 1.0;
        for (int i = 0; i < totalIntervals; i++) {
            double dt = times[i] - prevTime;
            double aI = alphaInterval(birth[i], death[i], dt);
            double bI = betaInterval(birth[i], death[i], dt);
            // beta = 1 - (1-beta)(1-bI)/(1 - beta*aI); in complement form (beta = 1 - betaComp):
            betaComp = betaComp * (1.0 - bI) / (1.0 - (1.0 - betaComp) * aI);
            if (i < totalIntervals - 1 && rho[i] > 0.0) {
                double ri = (SAModel && r != null) ? r[i] : 1.0;
                removalProduct *= 1.0 - ri * betaComp;
            }
            prevTime = times[i];
        }
        // number of individuals required at the final (present) time: the number of extant samples,
        // or 1 when only conditioning on at least one extant individual
        int nk = conditionOnAtLeastOneExtant ? 1 : N[totalIntervals - 1];
        survivalProb *= Math.pow(1.0 - betaComp, nk - 1) * removalProduct;

        if (survivalProb <= 0.0 || !Double.isFinite(survivalProb)) {
            return Double.NEGATIVE_INFINITY;
        }
        return survivalProb;
    }

    // Birth-death single-interval extinction probability over elapsed time x with rates lam, mu.
    // numerator coefficient is mu (alpha); see intervalFactor for the shared, overflow-safe form.
    private double alphaInterval(double lam, double mu, double x) {
        return intervalFactor(mu, lam, mu, x);
    }

    // Birth-death single-interval geometric-tail parameter over elapsed time x with rates lam, mu.
    // numerator coefficient is lam (beta); see intervalFactor for the shared, overflow-safe form.
    private double betaInterval(double lam, double mu, double x) {
        return intervalFactor(lam, lam, mu, x);
    }

    // Shared evaluation of coeff*(e-1)/(lam*e-mu) with e = exp((lam-mu)*x).
    // The exponent (lam-mu)*x can be large and positive, so e overflows to +Infinity and the
    // naive ratio becomes Inf/Inf = NaN. We keep the exponent <= 0 by dividing through by e when
    // lam > mu (equivalently using exp(-(lam-mu)*x)); the two branches are algebraically identical.
    private double intervalFactor(double coeff, double lam, double mu, double x) {
        double rDiff = lam - mu;
        if (Math.abs(rDiff) < 1e-12) return lam * x / (1.0 + lam * x); // critical (lam == mu) limit
        if (rDiff > 0.0) {
            double em = Math.exp(-rDiff * x);          // in (0, 1], never overflows
            return coeff * (1.0 - em) / (lam - mu * em);
        }
        double e = Math.exp(rDiff * x);                // in (0, 1], never overflows
        return coeff * (e - 1.0) / (lam * e - mu);
    }

    public double calculateJointTreeAndRho(TreeInterface tree) {
        logP = super.calculateTreeLogLikelihood(tree); //computes density of the tree given rho

        for (double thisRho : m_rho.get().getDoubleValues()) { // adjusts for the joint density of the tree and rho
            logP = logP - Math.log(thisRho);
        }
        
        logP = logP - Math.log(calculateSurvivalProbability()); // conditions on the total population size being at least the extant number of samples
        return logP;
    }

    @Override
    public boolean isStochastic() {
        return approxMarginal;
    }

    public double getMLVariance() {
        return mlVar;
    }

//    int count=0;

    @Override
    public double calculateTreeLogLikelihood(TreeInterface tree) {
        if (approxMarginal) {

            int dim = rhoSamplingTimes.get().getDimension();

            double[] rhoSample = new double[dim];

            double maxLogP = Double.NEGATIVE_INFINITY;
            double[] logPs = new double[numSamples];


            int validSamples = 0;

            for (int i = 0; i < numSamples; i++) {
                for (int d = 0; d < dim; d++) {
                    rhoSample[d] = Math.random(); // uniform [0,1]
                }

                StringBuilder sb = new StringBuilder();
                for (int d = 0; d < dim; d++) {
                    sb.append(rhoSample[d]);
                    if (d < dim - 1) {
                        sb.append(" ");
                    }
                }
                m_rho.setValue(sb.toString(), this);

                double logP = calculateJointTreeAndRho(tree);

                if (!Double.isInfinite(logP) && !Double.isNaN(logP)) {
                    logPs[validSamples++] = logP;
                    if (logP > maxLogP) {
                        maxLogP = logP;
                    }
                }
            }

            if (validSamples == 0) {
                return Double.NEGATIVE_INFINITY;
            }

            double sumExp = 0.0;
            double sumLogW = 0.0;
            double sumLogWSq = 0.0;

            for (int i = 0; i < validSamples; i++) {
                double logW = logPs[i] - maxLogP;  // log w_i
                double w = Math.exp(logW);         // exp(log w_i)

                sumExp += w;                       // For logZ
                sumLogW += logW;                   // For mean(log w_i)
                sumLogWSq += logW * logW;          // For variance(log w_i)
            }

            logP = Math.log(sumExp / validSamples) + maxLogP;

// Variance of log w_i
            double meanLogW = sumLogW / validSamples;
            double varLogW = (sumLogWSq - validSamples * meanLogW * meanLogW) / (validSamples - 1);

// Variance of log Z estimate via Delta method in log-space
            mlVar = varLogW / validSamples;
        }
        else {
            logP = calculateJointTreeAndRho(tree);
        }
        return logP;
    }

    public static void main(String[] args) {

//        Tree tree = new TreeParser();
//        tree.initByName("newick", "((A:2,B:2):1,C:3):0;",
//                "adjustTipHeights", false,
//                "IsLabelledNewick", true);
//
//        System.out.println(tree);
//
//        JointTreeAndRho jtar = new JointTreeAndRho();
//        jtar.initByName(
//                "tree", tree,
//                "origin", new RealParameter("5.0"),
//                "reproductiveNumber", new RealParameter("0.2"),
//                "becomeUninfectiousRate", new RealParameter("1.0"),
//                "samplingProportion", new RealParameter("0.0"),
//                "rho", new RealParameter("0.1 0.1 0.1"),
//                "removalProbability", new RealParameter("0.0")
//        );
//        System.out.println(jtar.totalIntervals);
//        System.out.println("logP=" + jtar.calculateLogP());
//        System.out.println("1-p0=" + jtar.calculateSurvivalProbability());
//        System.out.println("isRhoTip=" + Arrays.toString(jtar.isRhoTip));

        RealParameter birthRate = new RealParameter("3.0 2.0");
        RealParameter deathRate = new RealParameter("1.0");
        RealParameter rho = new RealParameter("0.5");
        RealParameter origin = new RealParameter("6.1");

        Tree tallTree = new TreeParser();
        tallTree.initByName("newick", "((A:3,B:3):3,C:6);",
                "IsLabelledNewick", true, "adjustTipHeights", true);

        BirthDeathSkylineModel model = new BirthDeathSkylineModel();
        model.initByName(
                "birthRate", birthRate,
                "deathRate", deathRate,
//                "birthRateChangeTimes", new RealParameter("0.0 0.5"),
//                "reverseTimeArrays", new BooleanParameter("true true true true true"),
                "samplingRate", new RealParameter("0.0"),
                "rho", rho,
                "tree", tallTree, // Pass the valid tree first
                "origin", origin,
                "conditionOnRoot", false,
                "conditionOnSurvival", true
        );
        System.out.println("logP=" + model.calculateTreeLogLikelihood(tallTree));
    }
}