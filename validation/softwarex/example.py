"""Example of the article (Section 3): risk of death in primary biliary cholangitis, with transplantation as a competing event.

    python example.py          needs survx[pandas,plot] and comprisk

pbc.csv is the data set pbc of the R package survival; survx.guide("prediction", folder="...") copies it as well."""
# -- fit
import pandas as pd
import survx

d = pd.read_csv("pbc.csv").dropna(subset=["trt"])   # randomised
d["years"] = d["time"] / 365.25
f = ("Event(years, status) ~ age + edema + log(bili) + albumin"
     " + log(protime)")
rate = survx.csc(f, d)           # Cox models, rates of both events
risk = survx.fg(f, d, cause=2)   # Fine-Gray model, risk of death
print(risk)
check = survx.ph_test(risk)      # are the effects constant over time?
# -- predict
two = pd.DataFrame({"age": 50, "edema": [0, 1], "bili": [1, 5],
                    "albumin": [3.6, 3.0], "protime": [10.5, 12]})
print(rate.predict(two, times=[2, 5, 10], cause=2))
print(risk.predict(two, times=[2, 5, 10]))
survx.cif_plot({"cause-specific Cox": rate, "Fine-Gray": risk},
               newdata=two, cause=2).save("risks.pdf")
# -- joint
d["oedema"] = (d["edema"] > 0).map({False: "no", True: "yes"})
both = survx.cifreg_binom("Event(years, status) ~ age + log(bili)"
    " + albumin + log(protime)", d, time=[5, 8], exposure="oedema",
    constant=False)
print(both)
print(survx.adjusted_risk(both, d, "oedema", cause=2, B=0))
# -- compare
from comprisk import CompetingRiskForest

class Forest:
    x = ["age", "edema", "bili", "albumin", "protime"]
    def __init__(self, formula, data):
        self.fit = CompetingRiskForest(500, random_state=1).fit(
            data[self.x], data["years"], data["status"])
    def predict(self, newdata, times, cause):
        risks = self.fit.predict_cif(newdata[self.x], times=times)
        return risks[:, cause - 1]

models = {"cause-specific Cox": survx.sx_model("csc"),
          "Fine-Gray": survx.sx_model("fg"),
          "forest (comprisk)": Forest}
cv = survx.compare_models(f, d, models=models, times=5, cause=2,
                          folds=10, rng=1)
print(cv)
