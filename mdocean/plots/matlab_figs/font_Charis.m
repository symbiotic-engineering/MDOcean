disp("Running test_charis.m")
x = [1 2 3];
y = [1 2 3];
f = figure;
plot(x,y)
xlabel('x-axis')
ylabel('y-axis')
set(gca,'FontName','Charis SIL')
save_fig_with_diagnostic(f, 'test_charis.pdf')
disp("test_charis.m complete")