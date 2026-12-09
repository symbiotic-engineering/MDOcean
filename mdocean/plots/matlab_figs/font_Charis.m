x = [1 2 3];
y = [1 2 3];
fonts_listfonts = listfonts()
fonts_java = java.awt.GraphicsEnvironment.getLocalGraphicsEnvironment().getAvailableFontFamilyNames()

f = figure;
plot(x,y)
xlabel('x-axis')
ylabel('y-axis')
set(gca,'FontName','Charis SIL')
save_fig_with_diagnostic(f, 'test_charis')
disp("test_charis.m complete")