function [base,extra,agg]=run_sales_nine_models_quick()
base=run_sales_reviewer('quick','order_time');
[extra,agg]=run_sales_two_neural_addon('quick','order_time');
assert(height(base)==7 && height(extra)==2 && height(agg)==9);
fprintf('Completed all nine models on the quick split.\n');
end
