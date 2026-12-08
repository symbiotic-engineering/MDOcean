disp("Running test_charis.m")
x = [1 2 3];
y = [1 2 3];
listfonts
f = figure;
plot(x,y)
xlabel('x-axis')
ylabel('y-axis')
set(gca,'FontName','Charis SIL')
save_fig_with_diagnostic(f, 'test_charis')
disp("test_charis.m complete")