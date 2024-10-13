% Sets default plot formatting (Position, interpreter, FontSize) to make
% them readable in reports
clc
close all

fontSize = 14;

set(groot, 'defaultfigureposition', [200 250 838 511])
list_factory = fieldnames(get(groot,'factory'));
index_interpreter = find(contains(list_factory,'Interpreter'));
for i = 1:length(index_interpreter)
    default_name = strrep(list_factory{index_interpreter(i)},'factory','default');
    set(groot, default_name,'latex');
end
set(groot, 'defaultAxesFontSize', fontSize);
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.6);
set(groot, 'defaultAxesTitleFontSizeMultiplier', 1.8);
set(groot, 'defaultLegendFontSize', 16);
set(groot, 'defaultTextFontSize', fontSize);

clear list_factory index_interpreter