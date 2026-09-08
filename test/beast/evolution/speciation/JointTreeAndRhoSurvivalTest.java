package beast.evolution.speciation;

import bdsky.evolution.speciation.JointTreeAndRho;
import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeParser;
import beast.base.inference.parameter.RealParameter;
import org.junit.Test;

import static org.junit.Assert.assertEquals;

public class JointTreeAndRhoSurvivalTest {

    private static final double TOL = 1e-9;

    // Closed-form single-rate birth-death survival to time T: 1 - alpha(T).
    private static double survival(double lambda, double mu, double T) {
        double e = Math.exp((lambda - mu) * T);
        return (lambda - mu) * e / (lambda * e - mu);
    }

    // Closed-form single-rate geometric-tail parameter beta(T): P(N_T >= n) = (1-alpha) beta^{n-1}.
    private static double beta(double lambda, double mu, double T) {
        double e = Math.exp((lambda - mu) * T);
        return lambda * (e - 1.0) / (lambda * e - mu);
    }

    private static Tree tree(String newick) {
        Tree t = new TreeParser();
        t.initByName("newick", newick, "adjustTipHeights", false, "IsLabelledNewick", true);
        return t;
    }

    private static JointTreeAndRho model(Object... inputs) {
        JointTreeAndRho jtar = new JointTreeAndRho();
        jtar.initByName(inputs);
        jtar.calculateLogP(); // populates birth/death/times/rho/r/N before survival is read
        return jtar;
    }

    @Test
    public void contemporaneousSingleRate() {
        double R0 = 1.5, delta = 1.0, origin = 5.0;
        double lambda = R0 * delta, mu = delta; // samplingProportion = 0
        JointTreeAndRho jtar = model(
                "tree", tree("((A:1,B:1):1,C:2):0.0;"), // three tips at the present -> n_k = 3
                "origin", new RealParameter(Double.toString(origin)),
                "reproductiveNumber", new RealParameter(Double.toString(R0)),
                "becomeUninfectiousRate", new RealParameter(Double.toString(delta)),
                "samplingProportion", new RealParameter("0.0"),
                "rho", new RealParameter("0.5"),
                "removalProbability", new RealParameter("0.0"));
        int nk = 3;
        double expected = survival(lambda, mu, origin) * Math.pow(beta(lambda, mu, origin), nk - 1);
        assertEquals(expected, jtar.calculateSurvivalProbability(), TOL);
    }

    @Test
    public void serialSingleRate() {
        double R0 = 0.2, delta = 1.0, origin = 5.0;
        double lambda = R0 * delta, mu = delta;
        JointTreeAndRho jtar = model(
                "tree", tree("((A:1,B:2):1,C:1):0.0;"), // tip heights 1, 0, 2 -> n_k = 1
                "origin", new RealParameter(Double.toString(origin)),
                "reproductiveNumber", new RealParameter(Double.toString(R0)),
                "becomeUninfectiousRate", new RealParameter(Double.toString(delta)),
                "samplingProportion", new RealParameter("0.0"),
                "rho", new RealParameter("0.1 0.1 0.1"),
                "removalProbability", new RealParameter("0.0"));
        assertEquals(survival(lambda, mu, origin), jtar.calculateSurvivalProbability(), TOL);
    }

    @Test
    public void piecewiseRatesNoRemoval() {
        JointTreeAndRho jtar = model(
                "tree", tree("((A:1,B:2):1,C:1):0.0;"),
                "origin", new RealParameter("5.0"),
                "reproductiveNumber", new RealParameter("2.0 0.5"),
                "birthRateChangeTimes", new RealParameter("0.0 2.5"),
                "becomeUninfectiousRate", new RealParameter("1.0"),
                "samplingProportion", new RealParameter("0.0"),
                "rho", new RealParameter("0.1 0.1 0.1"),
                "removalProbability", new RealParameter("0.0"));
        assertEquals(0.4297831842, jtar.calculateSurvivalProbability(), 1e-7);
    }

    @Test
    public void piecewiseRatesWithRemoval() {
        JointTreeAndRho jtar = model(
                "tree", tree("((A:1,B:2):1,C:1):0.0;"),
                "origin", new RealParameter("5.0"),
                "reproductiveNumber", new RealParameter("2.0 0.5"),
                "birthRateChangeTimes", new RealParameter("0.0 2.5"),
                "becomeUninfectiousRate", new RealParameter("1.0"),
                "samplingProportion", new RealParameter("0.0"),
                "rho", new RealParameter("0.1 0.1 0.1"),
                "removalProbability", new RealParameter("0.3"));
        assertEquals(0.4123746086, jtar.calculateSurvivalProbability(), 1e-7);
    }
}
