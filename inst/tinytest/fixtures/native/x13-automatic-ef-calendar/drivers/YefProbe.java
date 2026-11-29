import jdplus.toolkit.base.api.data.DoubleSeq;
import jdplus.toolkit.base.api.timeseries.TsData;
import jdplus.toolkit.base.api.timeseries.TsDomain;
import jdplus.toolkit.base.api.timeseries.TsPeriod;
import jdplus.toolkit.base.api.timeseries.regression.ModellingContext;
import jdplus.toolkit.base.api.timeseries.regression.Variable;
import jdplus.toolkit.base.core.math.matrices.FastMatrix;
import jdplus.toolkit.base.core.modelling.GeneralLinearModel;
import jdplus.toolkit.base.core.regsarima.regular.RegSarimaModel;
import jdplus.toolkit.base.core.sarima.SarimaModel;
import jdplus.toolkit.base.core.stats.likelihood.LikelihoodStatistics;
import jdplus.x13.base.api.regarima.EasterSpec;
import jdplus.x13.base.api.regarima.RegArimaSpec;
import jdplus.x13.base.api.regarima.RegressionSpec;
import jdplus.x13.base.api.regarima.TradingDaysSpec;
import jdplus.x13.base.api.x13.X13Spec;
import jdplus.x13.base.core.x13.X13Kernel;
import jdplus.x13.base.core.x13.X13Results;
import jdplus.x13.base.r.X13;

/**
 * m23-yef capture probe (21-I stage-3 prerequisite): the public y_ef
 * (preprocessing forecast standard errors) surface on ATD/easter-landed
 * automatic X-13 fits. Corpora and template specs are byte-identical to the
 * frozen EaProbe/Td1Probe batteries (stage-2 easter / stage-1 TD-only
 * evidence); each cell is one (template, corpus) pair, printed with the
 * landing state, the final-likelihood surface, the y_ef words at horizons
 * {1, 7, 12} as RAW BIT PATTERNS (the published getData("y_ef(h)") product,
 * asserted word-identical to getPreprocessing().forecasts(h)
 * .getForecastsStdev(), mirroring X13FixedTemplateProbe), and the FUTURE rows
 * of the interface-default regressionMatrix over the 12-month extended domain
 * (the design the JVM's internalForecasts feeds to RegArimaForecasts
 * .calcForecast) at %.17g.
 *
 * Usage: java YefProbe <rsa3|td2noe|td7noe|td2noadj|rsa4|rsa5c|eonotd>
 * <clean|tdeff|air>
 */
public class YefProbe {

  static final String HEX_RSA4
      = "0ab7010a060a0010011801120b080a1900000000000000c01a1f0a040a02414f0a040a024c530a040a025443120029666666666666e63f301e220c18012202100130013a0210012a4c080111666666666666ee3f19000000000000f03f21280af4893c49c23f29cdccccccccccf03f31d151812fae7ef03f392fbae8a28b2ef23f419a9999999999b93f4967202a1dd933f03f580132161a0a08011001300250016200220808011008180152003a0b0a001148afbc9af2d77a3e1224100122010029000000000000f83f31000000000000044038ffffffffffffffffff0160031a16100219000000000000f03f21000000000000f03f2801";
  static final String HEX_RSA5C
      = "0ab7010a060a0010011801120b080a1900000000000000c01a1f0a040a02414f0a040a024c530a040a025443120029666666666666e63f301e220c18012202100130013a0210012a4c080111666666666666ee3f19000000000000f03f21280af4893c49c23f29cdccccccccccf03f31d151812fae7ef03f392fbae8a28b2ef23f419a9999999999b93f4967202a1dd933f03f580132161a0a08061001300250016200220808011008180152003a0b0a001148afbc9af2d77a3e1224100122010029000000000000f83f31000000000000044038ffffffffffffffffff0160031a16100219000000000000f03f21000000000000f03f2801";

  static final double[] AIR = {
    112.0,118.0,132.0,129.0,121.0,135.0,148.0,148.0,136.0,119.0,104.0,118.0,115.0,126.0,141.0,135.0,125.0,149.0,170.0,170.0,158.0,133.0,114.0,140.0,145.0,150.0,178.0,163.0,172.0,178.0,199.0,199.0,184.0,162.0,146.0,166.0,171.0,180.0,193.0,181.0,183.0,218.0,230.0,242.0,209.0,191.0,172.0,194.0,196.0,196.0,236.0,235.0,229.0,243.0,264.0,272.0,237.0,211.0,180.0,201.0,204.0,188.0,235.0,227.0,234.0,264.0,302.0,293.0,259.0,229.0,203.0,229.0,242.0,233.0,267.0,269.0,270.0,315.0,364.0,347.0,312.0,274.0,237.0,278.0,284.0,277.0,317.0,313.0,318.0,374.0,413.0,405.0,355.0,306.0,271.0,306.0,315.0,301.0,356.0,348.0,355.0,422.0,465.0,467.0,404.0,347.0,305.0,336.0,340.0,318.0,362.0,348.0,363.0,435.0,491.0,505.0,404.0,359.0,310.0,337.0,360.0,342.0,406.0,396.0,420.0,472.0,548.0,559.0,463.0,407.0,362.0,405.0,417.0,391.0,419.0,461.0,472.0,535.0,622.0,606.0,508.0,461.0,390.0,432.0
  };

  static String g(double d) {
    return String.format("%.17g", d);
  }

  static String bits(double d) {
    return String.format("%016x", Double.doubleToRawLongBits(d));
  }

  static byte[] unhex(String h) {
    byte[] b = new byte[h.length() / 2];
    for (int i = 0; i < b.length; ++i) {
      b[i] = (byte) Integer.parseInt(h.substring(2 * i, 2 * i + 2), 16);
    }
    return b;
  }

  static double[] clean(int n) {
    double[] y = new double[n];
    for (int t = 0; t < n; ++t) {
      double k = t + 1;
      y[t] = 50 + 0.05 * k + 5 * StrictMath.sin(2 * StrictMath.PI * k / 12)
          + 3 * StrictMath.cos(4 * StrictMath.PI * k / 12)
          + 0.5 * StrictMath.sin(14 * StrictMath.PI * k / 12);
    }
    return y;
  }

  static double[] tdeff(int n) {
    double[] y = new double[n];
    int year = 1990, month = 1;
    int k = 0;
    for (int t = 0; t < n; ++t) {
      int len = java.time.LocalDate.of(year, month, 1).lengthOfMonth();
      double s = 0;
      for (int d = 1; d <= len; ++d) {
        java.time.LocalDate dt = java.time.LocalDate.of(year, month, d);
        int wd = dt.getDayOfWeek().getValue() - 1;
        double w;
        switch (wd) {
          case 0: w = 0.9; break;
          case 1: w = 1.15; break;
          case 2: w = 0.8; break;
          case 3: w = 1.25; break;
          case 4: w = 0.6; break;
          default: w = 0.0; break;
        }
        double noise = 0.15 * StrictMath.sin(k * 0.7 + 1) + 0.1 * StrictMath.sin(k * 2.3);
        s += (20.0 + 0.02 * k + noise) * w;
        ++k;
      }
      y[t] = s;
      ++month;
      if (month == 13) {
        month = 1;
        ++year;
      }
    }
    return y;
  }

  static TsData ts(String kind) {
    double[] v;
    int y0, m0;
    switch (kind) {
      case "air":
        v = AIR; y0 = 1949; m0 = 1; break;
      case "tdeff":
        v = tdeff(156); y0 = 1990; m0 = 1; break;
      default:
        v = clean(96); y0 = 1990; m0 = 1; break;
    }
    return TsData.of(TsPeriod.monthly(y0, m0), DoubleSeq.of(v));
  }

  static X13Spec spec(String tpl) {
    if (tpl.equals("td7noe") || tpl.equals("rsa5c")) {
      X13Spec base = X13.specOf(unhex(HEX_RSA5C));
      if (tpl.equals("rsa5c")) {
        return base;
      }
      RegArimaSpec reg = base.getRegArima();
      RegressionSpec rgp = reg.getRegression().toBuilder().easter(EasterSpec.none())
          .buildWithoutValidation();
      return base.toBuilder().regArima(reg.toBuilder().regression(rgp)
          .buildWithoutValidation()).buildWithoutValidation();
    }
    X13Spec base = X13.specOf(unhex(HEX_RSA4));
    if (tpl.equals("rsa4")) {
      return base;
    }
    RegArimaSpec reg = base.getRegArima();
    RegressionSpec.Builder rgp = reg.getRegression().toBuilder().easter(EasterSpec.none());
    if (tpl.equals("rsa3")) {
      rgp.tradingDays(TradingDaysSpec.none());
    } else if (tpl.equals("eonotd")) {
      rgp.tradingDays(TradingDaysSpec.none());
      rgp.easter(base.getRegArima().getRegression().getEaster());
    } else if (tpl.equals("td2noadj")) {
      TradingDaysSpec td = reg.getRegression().getTradingDays();
      rgp.tradingDays(TradingDaysSpec.td(td.getTradingDaysType(),
          td.getLengthOfPeriodType(), td.getRegressionTestType(), false));
    }
    return base.toBuilder()
        .regArima(reg.toBuilder().regression(rgp.buildWithoutValidation())
            .buildWithoutValidation())
        .buildWithoutValidation();
  }

  static void dumpRow(String tag, TsData series) {
    if (series == null) {
      System.out.println(tag + " null");
      return;
    }
    TsPeriod period = series.getStart();
    DoubleSeq values = series.getValues();
    StringBuilder sb = new StringBuilder(tag).append(' ').append(period.year())
        .append(' ').append(period.annualPosition() + 1).append(' ').append(values.length());
    for (int i = 0; i < values.length(); ++i) {
      sb.append(' ').append(bits(values.get(i)));
    }
    System.out.println(sb);
  }

  public static void main(String[] args) throws Exception {
    String tpl = args[0];
    String kind = args[1];
    X13Spec spec = spec(tpl);
    RegArimaSpec reg = spec.getRegArima();
    RegressionSpec rg = reg.getRegression();
    TradingDaysSpec td = rg.getTradingDays();
    System.out.println("specinfo " + tpl + " td=" + td.getTradingDaysType()
        + " lp=" + td.getLengthOfPeriodType() + " test=" + td.getRegressionTestType()
        + " autoAdjust=" + td.isAutoAdjust() + " automatic=" + td.isAutomatic()
        + " easter=" + rg.getEaster().getType() + "/" + rg.getEaster().getTest()
        + "/" + rg.getEaster().getDuration()
        + " fn=" + reg.getTransform().getFunction()
        + " aicdiff=" + g(rg.getAicDiff()));
    TsData data = ts(kind).cleanExtremities();
    X13Kernel k = X13Kernel.of(spec, new ModellingContext());
    X13Results r;
    long t0 = System.nanoTime();
    try {
      r = k.process(data, null);
    } catch (Exception ex) {
      System.out.println("run THROW " + ex.getClass().getName() + " " + ex.getMessage());
      return;
    }
    long t1 = System.nanoTime();
    System.out.println("timing " + tpl + " " + kind + " elapsed_ms=" + (t1 - t0) / 1000000);
    if (r == null) {
      System.out.println("run NULL results (kernel failure path)");
      return;
    }
    System.out.println("case " + tpl + "/" + kind);
    RegSarimaModel m = r.getPreprocessing();
    GeneralLinearModel.Description<?> dsc = m.getDescription();
    System.out.println("fact " + tpl + "/" + kind + " log " + dsc.isLogTransformation()
        + " mean " + m.isMeanCorrection()
        + " lopTransform " + dsc.getLengthOfPeriodTransformation());
    Variable<?>[] vars = dsc.getVariables();
    System.out.println("fact " + tpl + "/" + kind + " variables " + vars.length);
    for (int i = 0; i < vars.length; ++i) {
      Variable<?> v = vars[i];
      System.out.println("var " + i + " name=" + v.getName() + " dim=" + v.dim()
          + " core=" + v.getCore().getClass().getSimpleName());
    }
    SarimaModel ar = m.arima();
    GeneralLinearModel.Estimation e = m.getEstimation();
    if (ar == null || e == null) {
      System.out.println("run NO MODEL (skip)");
      return;
    }
    DoubleSeq pars = ar.parameters();
    StringBuilder ps = new StringBuilder();
    for (int i = 0; i < pars.length(); ++i) {
      if (i > 0) {
        ps.append(' ');
      }
      ps.append(g(pars.get(i)));
    }
    System.out.println("fact " + tpl + "/" + kind + " armapars " + ps);
    System.out.println("fact orders " + ar.orders().getP() + " " + ar.orders().getD() + " "
        + ar.orders().getQ() + " " + ar.orders().getBp() + " " + ar.orders().getBd() + " "
        + ar.orders().getBq());
    LikelihoodStatistics ls = e.getStatistics();
    System.out.println("fact stats eff " + ls.getEffectiveObservationsCount()
        + " npar " + ls.getEstimatedParametersCount()
        + " ssq " + bits(ls.getSsqErr()));
    DoubleSeq coefs = e.getCoefficients();
    StringBuilder cs = new StringBuilder("coefficients");
    for (int i = 0; i < coefs.length(); ++i) {
      cs.append(' ').append(bits(coefs.get(i)));
    }
    System.out.println(cs);
    // The published y_ef product, cross-checked against the preprocessing
    // forecasts path (mirrors X13FixedTemplateProbe). Capture-order audit: the
    // y_ef words are INVARIANT under every probe ordering tried (pure
    // getData, assertion-only, +dmx, +cov/ty witnesses before or after) —
    // verified on the td2noe/tdeff witness cell — so the witness sections
    // below are placed last only for shape symmetry with the native driver.
    for (int h : new int[]{1, 7, 12}) {
      TsData se = r.getData("y_ef(" + h + ")", TsData.class);
      if (se == null || !se.equals(m.forecasts(h).getForecastsStdev())) {
        throw new AssertionError("y_ef(" + h + ")");
      }
      dumpRow("y_ef_" + h, se);
    }
    // The design the reference feeds to RegArimaForecasts.calcForecast:
    // regressionMatrix over the 12-month extended description domain; print
    // the FUTURE rows (the in-sample rows are the estimation design).
    TsDomain domain = dsc.getDomain();
    FastMatrix ext = m.regressionMatrix(domain.extend(0, 12));
    if (ext == null) { // no regressors at all (rsa3/air): the extended design
      System.out.println("dmx shape null"); // does not exist
    } else {
    long rows = ext.getRowsCount(), cols = ext.getColumnsCount();
    System.out.println("dmx shape " + rows + "x" + cols
        + " n=" + domain.getLength());
    for (int j = domain.getLength(); j < rows; ++j) {
      StringBuilder row = new StringBuilder("dmxrow " + j);
      for (int c = 0; c < cols; ++c) {
        row.append(' ').append(g(ext.get(j, c)));
      }
      System.out.println(row);
    }
    }
    // Witness-only sections (parsed by the panel test, never by the y_ef
    // pairing): the UNSCALED final likelihood covariance and the response the
    // reference filters (no subtracted variable exists on these landings, so
    // regY() == transformedSeries()).
    var vc = e.getCoefficientsCovariance();
    StringBuilder vs = new StringBuilder("cov");
    for (int i = 0; i < vc.getRowsCount(); ++i) {
      for (int j2 = 0; j2 < vc.getColumnsCount(); ++j2) {
        vs.append(' ').append(bits(vc.get(i, j2)));
      }
    }
    System.out.println(vs);
    dumpRow("ty", m.transformedSeries());
  }
}
