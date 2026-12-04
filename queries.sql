-- name: group_summary
-- Patients, deaths and crude death share by performance-status group (ECOG)
SELECT ecog_group, count(*) AS patients, sum(died) AS deaths,
       round(100.0*sum(died)/count(*),1) AS death_pct, round(avg(age),1) AS avg_age,
       round(avg(wt_loss),1) AS avg_weight_loss_lb
FROM patients GROUP BY ecog_group ORDER BY ecog_group;

-- name: sex_summary
SELECT sex, count(*) AS patients, sum(died) AS deaths, round(100.0*sum(died)/count(*),1) AS death_pct
FROM patients GROUP BY sex ORDER BY sex;
