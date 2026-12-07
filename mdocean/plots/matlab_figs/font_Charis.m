x = [1 2 3];
y = [1 2 3];
f = figure;
plot(x,y)
xlabel('x-axis')
ylabel('y-axis')
set(gca,'FontName','Charis SIL')
save_pdf(f, 'test_charis.pdf')