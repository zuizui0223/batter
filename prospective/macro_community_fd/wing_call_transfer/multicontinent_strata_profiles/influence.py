"""After-score sensitivity to single-species exclusions in the regional call comparison."""
import pandas as pd

from score import EFFORT, LAYERS, ROOT, evaluate, model_data, predict


def run():
    data, models, _, kernel = model_data(regional=True)
    rows = []
    for threshold in [5, 10]:
        eligible = data[data[LAYERS].sum(axis=1) >= threshold]
        complete = eligible.dropna(subset=models["aspect_diet_call"] + ["tip"])
        for held in EFFORT:
            test = complete[complete.forest.eq(held)]
            train = complete[complete.forest.ne(held) & ~complete.species.isin(test.species)]
            for role, original in [("test",test),("train",train)]:
                for species in original.species:
                    training = train[train.species.ne(species)] if role == "train" else train
                    sample = test[test.species.ne(species)] if role == "test" else test
                    if min(len(training),len(sample)) < 3:
                        continue
                    scores = {}
                    for name in ["base","aspect_diet","aspect_diet_call"]:
                        lp = predict(training,sample,models[name],kernel)
                        loss, mse = evaluate(sample,lp)
                        scores[name] = (loss.mean(),mse)
                    for reference in ["base","aspect_diet"]:
                        rows.append(dict(threshold=threshold,held_forest=held,omitted_from=role,
                                         omitted_species=species,reference=reference,train=len(training),
                                         test=len(sample),log_loss_gain=scores[reference][0]-scores["aspect_diet_call"][0],
                                         pair_mse_gain=scores[reference][1]-scores["aspect_diet_call"][1]))
    pd.DataFrame(rows).to_csv(ROOT/"influence.csv",index=False,float_format="%.10g")


if __name__ == "__main__":
    run()
